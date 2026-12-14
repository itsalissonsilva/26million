"""Local, axisymmetric mass fits in kpc, km/s, Msun/pc^2 and Msun/pc^3."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse.linalg import spsolve
from scipy.special import ndtr, ndtri
from scipy.stats import qmc

from src.mcmillan import Expansion, Grid, bulge_radius, bulge_shape, vertical

LAYERS = ("thin", "thick", "cold", "warm1", "warm2", "molecular", "ionized")
GAUSS_X, GAUSS_W = np.polynomial.legendre.leggauss(16)


def terms(law, s, q):
    """Signed normalized kernels. The combined profile has <z^2> = 2 s^2."""
    if law == "core":
        b = s/np.sqrt(1+q*q)
        return [(1/(1-q*q), b, "exp"), (-q*q/(1-q*q), q*b, "exp")]
    scale = {"sech": np.sqrt(24)/np.pi, "gauss": np.sqrt(np.pi), "exp": 1}
    return [(1., s*scale[law], law)]


def density_integral(z, s, law, q, index=0):
    return sum(a*vertical(z, d, kind)[index] for a, d, kind in terms(law, s, q))


def sphere(s, law, q, zsun):
    """Average stellar kernel over a 100 pc sphere, splitting at z=0."""
    out = 0.
    cut = -zsun/.1
    for lo, hi in [(-1, cut), (cut, 1)]:
        for x, w in zip(GAUSS_X, GAUSS_W):
            u = (lo+hi+(hi-lo)*x)/2
            out += .375*(hi-lo)*w*(1-u*u)*density_integral(zsun+.1*u, s, law, q)
    return out


def layers(fit, p, cfg, base):
    star = fit.split("_")[0]
    for i, name in enumerate(LAYERS):
        if i < 2:
            rd = p["rd"] if i == 0 else base["reference"]["thick"][1]
            law, hole = star, 0.
        else:
            _, rd, _, hole = base["reference"]["H2" if name == "molecular" else "HI"]
            law = "sech" if fit == "sech_gas" else cfg["gas"]["law"][i-2]
        yield name, p[name], p["s_"+name], law, rd, hole


def unit_disk(grid, s, law, rd, hole, q):
    return sum(w*grid.disk((1., rd, d, hole, k)) for w, d, k in terms(law, s, q))


def halo_v2(R, a, G):
    x = R/a
    return 4*np.pi*G*1.e9*a**3*(np.log1p(x)-x/(1+x))/R


def halo_phi(r, a, G):
    return -4*np.pi*G*1.e9*a**3*np.log1p(r/a)/r


def fields(grid, fit, p, cfg, base):
    phi = [col*np.exp(p["R0"]/rd+hole/p["R0"])*unit_disk(
        grid, s, law, rd, hole, cfg["rounded_q"])
        for _, col, s, law, rd, hole in layers(fit, p, cfg, base)]
    phi.extend([p["bulge"]*grid.unit_bulge, p["halo"]*halo_phi(grid.r, p["rh"], grid.G)])
    arr = np.array(phi).reshape(len(phi), len(grid.rs), -1)
    kz = (arr[:, :, -1]-arr[:, :, -2]).sum(axis=0)/(2*grid.dz)
    return np.ascontiguousarray(arr[:, :, :-2]), kz/(2*np.pi*grid.G*1e6)


class Probes:
    """Unit field responses at survey coordinates using the same basis as Grid."""
    disk = Grid.disk

    def __init__(self, base, radii):
        self.G = base["G_pc"]/1000
        ro = base["ro_kpc"]
        self.radii = np.atleast_1d(radii)
        self.dr, self.dz = .001, .0001
        delta = np.array([-self.dr, self.dr])
        self.R = np.array([np.r_[r+delta, 6+delta, 20+delta, r, r, r, r]
                           for r in self.radii]).ravel()
        self.z = np.tile([0.]*7+[.4, 1.1-self.dz, 1.1+self.dz], len(self.radii))
        self.r = np.hypot(self.R, self.z)
        self.disk_basis = Expansion(self.R, self.z, 2.5*ro, 30, 30)
        b = Expansion(self.R, self.z, .1*ro, 20, 10)
        self.unit_bulge = self.G*1e9*b.apply(bulge_shape(bulge_radius(*b.nodes[:2])))

    def observables(self, phi):
        pairs = phi.reshape(-1, 5, 2)
        diff = pairs[:, :, 1]-pairs[:, :, 0]
        diff[:, 0] *= self.radii/(2*self.dr)
        diff[:, 1:3] *= np.array([6, 20])/(2*self.dr)
        diff[:, 4] /= 2*self.dz*2*np.pi*self.G*1e6
        return diff

    def direct(self, fit, p, cfg, base):
        phi = p["bulge"]*self.unit_bulge + p["halo"]*halo_phi(self.r, p["rh"], self.G)
        for _, col, s, law, rd, hole in layers(fit, p, cfg, base):
            phi += col*np.exp(p["R0"]/rd+hole/p["R0"])*unit_disk(
                self, s, law, rd, hole, cfg["rounded_q"])
        return self.observables(phi)[0]


class Responses:
    """Interpolate five *linear* observables per unit local surface density."""
    def __init__(self, cfg, base):
        self.cfg, self.base = cfg, base
        self.r = np.linspace(8.04, 8.51, 7)
        self.probe = Probes(base, self.r)
        self.cache = {}
        self.bulge = self.spline((self.r,), self.probe.observables(self.probe.unit_bulge))

    @staticmethod
    def spline(axes, values):
        return RegularGridInterpolator(axes, values, method="cubic", solver=spsolve)

    def disk(self, R, s, law, rd, hole):
        varying = np.ndim(rd) > 0
        key = (law, None if varying else rd, hole)
        if key not in self.cache:
            ds = np.linspace(*self.cfg["stars"]["rd_limits"], 13) if varying else [rd]
            logs = np.linspace(np.log(.012), np.log(6.), 43)
            def one(d, h):
                phi = unit_disk(self.probe, np.exp(h), law, d, hole, self.cfg["rounded_q"])
                return self.probe.observables(phi)*np.exp(self.r/d+hole/self.r)[:, None]
            data = np.array([[one(d, h) for h in logs] for d in ds])
            self.cache[key] = (self.spline((ds, logs, self.r), data) if varying
                               else self.spline((logs, self.r), data[0]))
        coords = (rd, np.log(s), R) if varying else (np.log(s), R)
        return self.cache[key](coords)

    def predict(self, family, p):
        R, a = p["R0"], p["rh"]
        G, q = self.probe.G, self.cfg["rounded_q"]
        bary = self.bulge(R[:, None])*p["bulge"][:, None]
        rho, column, avg = 0., 0., 0.
        for name, col, s, law, rd, hole in layers(family, p, self.cfg, self.base):
            bary += col[:, None]*self.disk(R, s, law, rd, hole)
            rho += col*density_integral(0., s, law, q)/1000
            column += 2*col*density_integral(1., s, law, q, 2)
            if name in LAYERS[:2]:
                avg += col*sphere(s, law, q, p["z"])/1000
        stars = self.cfg["stars"]
        p["rho100"] = avg*(1-stars["brown_column"]/stars["column"][0])
        # Conditional parameterization in local circular speed, without a halo-density prior.
        halo = (p["vc"]**2-bary[:, 0])/halo_v2(R, a, G)
        p["halo"] = halo
        x = R/a
        p["rho_dm"] = halo/(x*(1+x)**2)
        p["rho0"] = rho + p["rho_dm"] + p["bulge"]*bulge_shape(R)
        for t, w in zip(GAUSS_X, GAUSS_W):
            y = np.hypot(R, t)/a
            column += 1000*w*(halo/(y*(1+y)**2)+p["bulge"]*bulge_shape(bulge_radius(R, t)))
        p["column1000"] = column
        for j, r in enumerate([6, 20], start=1):
            p[f"v{r}"] = np.sqrt(np.maximum(0., bary[:, j]+halo*halo_v2(r, a, G)))
        p["slope"] = (p["v20"]-p["v6"])/14
        p["phi400"] = bary[:, 3]+halo*(halo_phi(np.hypot(R, .4), a, G)-halo_phi(R, a, G))
        r = np.hypot(R, 1.1)
        p["kz1100"] = bary[:, 4]+halo*halo_v2(r, a, G)*1.1/r**2/(2*np.pi*G*1e6)
        return p

def propose(cfg, base, seed, power):
    stars, gas, dyn = (cfg[k] for k in ("stars", "gas", "dynamics"))
    rows = iter(qmc.Sobol(25, scramble=True, seed=seed).random_base2(power).T)

    def normal(pair, bounds=None):
        m, s = pair
        u = next(rows)
        if bounds is not None:
            lo, hi = ndtr((np.array(bounds)-m)/s)
            u = lo+(hi-lo)*u
        return m+s*ndtri(u)

    def uniform(pair):
        return pair[0]+(pair[1]-pair[0])*next(rows)

    p = {"stars": normal(stars["column"])}
    x, y = ndtri(next(rows)), ndtri(next(rows))
    r = stars["height_corr"]
    for i, a in enumerate([x, r*x+np.sqrt(1-r*r)*y]):
        p["s_"+LAYERS[i]] = stars["s_kpc"][i]*np.exp(stars["log_sd"][i]*a)
    p["thick_fraction"] = uniform(stars["thick_fraction"])
    p["thick"] = p["stars"]*p["thick_fraction"]
    p["thin"] = p["stars"]-p["thick"]
    p["rd"] = normal(stars["rd_kpc"], stars["rd_limits"])
    for key, name in zip(["HI", "H2", "HII"], ["atomic", "molecular", "ionized"]):
        p[name] = normal(gas[key], (0., np.inf))
    w = np.array([c*np.exp(gas["part_log_sd"]*ndtri(next(rows))) for c in gas["HI_parts"]])
    p.update(zip(LAYERS[2:5], w*p["atomic"]/w.sum(axis=0)))
    for name, width, law in zip(gas["layers"], gas["width_kpc"], gas["law"]):
        s = width/2 if law == "gauss" else width
        p["s_"+name] = s*np.exp(gas["width_log_sd"]*ndtri(next(rows)))
    for name in ("R0", "omega", "U", "V", "W"):
        p[name] = normal(dyn[name])
    p["stream"] = dyn["streaming_sd"]*ndtri(next(rows))
    p["vc"] = p["R0"]*p["omega"]-p["V"]-p["stream"]
    p["bulge"] = base["reference"]["bulge"]*normal([1., dyn["bulge_rel_sd"]])
    p["rh"] = uniform(dyn["rh"])
    p["z"] = uniform(base["z_pc_range"])/1000
    assert next(rows, None) is None
    return p


def weights(fit, p, cfg):
    """Joint summary-data penalty, dividing out the sampled column factor."""
    stars, dyn = cfg["stars"], cfg["dynamics"]
    alt = fit.endswith("_alt")
    phi, sig, floor = dyn["alternative" if alt else "phi400"]
    center, lo, hi = stars["rho100"]
    delta = p["rho100"]-(stars["alternative"] if alt else center)
    z = np.array([(p["stars"]-stars["column"][0])/stars["column"][1],
                  delta/np.hypot(np.where(delta < 0., lo, hi), stars["mismatch"]),
                  (p["phi400"]-phi)/np.hypot(sig, floor)])
    corr = np.eye(3) if alt else np.array(dyn["correlation_stars_rho_phi"])
    if fit.endswith("_free"):
        z, corr = z[:2], corr[:2, :2]
    slope, stat, sys = dyn["slope"]
    chi = np.sum(z*(np.linalg.solve(corr, z)), axis=0) - z[0]**2
    chi += (p["slope"]-slope)**2/(stat**2+sys**2+dyn["slope_floor"]**2)
    low, high = dyn["local_halo_limits"]
    keep = (p["rho_dm"] >= low) & (p["rho_dm"] <= high) & (p["s_thin"] < p["s_thick"])
    w = np.where(keep, np.exp(-.5*chi), 0.)
    if not np.isfinite(w).all() or w.sum() <= 0:
        raise ValueError("Degenerate importance weights")
    return w


def stratify(w, n, seed):
    rng = np.random.default_rng(seed)
    # Randomize Sobol order before drawing one point per equal-probability stratum.
    idx = rng.permutation(len(w))
    cdf = w[idx].cumsum()
    cdf /= cdf[-1]
    return idx[np.searchsorted(cdf, (np.arange(n)+rng.random(n))/n, side="right")]


def quantiles(x, w, levels=(.05, .5, .95)):
    keep = w > 0
    ix = np.argsort(x[keep])
    v = w[keep][ix]
    return np.interp(levels, (v.cumsum()-.5*v)/v.sum(), x[keep][ix])
