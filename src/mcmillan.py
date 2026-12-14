"""Axisymmetric McMillan fields in physical units. See research/logs/0013-components.md."""
import numpy as np
from scipy.special import erf, eval_gegenbauer, eval_legendre, gammaln

NAMES = ("thin", "thick", "HI", "H2", "bulge", "halo")


def vertical(z, d, law):
    """Return normalized density, integral twice from zero and first integral.

    d is column/(2 * midplane density), in kpc. The integrals vanish at zero.
    """
    u = np.abs(z) / d
    if law == "exp":
        return np.exp(-u)/(2*d), .5*d*(np.expm1(-u)+u), -.5*np.sign(z)*np.expm1(-u)
    if law == "sech":
        t = np.tanh(z/d)
        return (1-t*t)/(2*d), .5*d*(np.logaddexp(u, -u)-np.log(2.)), .5*t
    if law == "gauss":
        g = np.exp(-np.pi*u*u/4)
        first = .5*erf(np.sqrt(np.pi)*z/(2*d))
        return g/(2*d), z*first + d*(g-1)/np.pi, first
    raise ValueError(law)


def disks(model, profile, gas_factor=1.):
    """Model rows have surface densities in Msun/pc^2, lengths in kpc."""
    if profile not in ("native", "stars", "stars_rms", "gas", "both"):
        raise ValueError(profile)
    for i, name in enumerate(NAMES[:4]):
        sigma, scale, h, hole = model[name]
        if i < 2:
            smooth = profile in ("stars", "both", "stars_rms")
            d = h*np.sqrt(24)/np.pi if profile == "stars_rms" else h
            yield sigma, scale, d, hole, "sech" if smooth else "exp"
        else:
            law = "gauss" if profile in ("gas", "both") else "sech"
            yield sigma*gas_factor, scale, 2*h, hole, law


def column(r, disk):
    sigma, scale, _, hole, _ = disk
    return sigma*np.exp(-r/scale-hole/r)


def residual(R, z, r, disk):
    """Poisson source after removing the analytic disk term 4 pi G Sigma(r) H(z)."""
    _, scale, d, hole, law = disk
    h, H, first = vertical(z, d, law)
    D = hole/r**2-1/scale
    return ((column(R, disk)-column(r, disk))*h
            - column(r, disk)*((D**2-2*hole/r**3)*H + 2*D/r*(H+z*first)))


class Expansion:
    """Hernquist-Ostriker expansion specialized to even, axisymmetric sources.

    The precomputed matrices map physical density to a potential divided by G.
    Use the orders, angular symmetry and normalization of galpy 1.12.2.
    """
    def __init__(self, R, z, a, N, L, quad=1):
        x, wx = np.polynomial.legendre.leggauss(quad*max(20, N+3*L//2+1))
        mu, wm = np.polynomial.legendre.leggauss(quad*max(20, L+1))
        r = a*(1+x)/(1-x)
        self.nodes = (r[:, None]*np.sqrt(1-mu**2), r[:, None]*mu, r[:, None])
        xw = wx*a**3*(1+x)**2/(1-x)**4
        radius = np.hypot(R, z)
        y = (radius-a)/(radius+a)
        n = np.arange(N)
        source, target = [], []
        for l in range(0, L, 2):
            alpha = 2*l+1.5
            k = .5*n*(n+4*l+3)+(l+1)*(2*l+1)
            # Combine radial normalization, azimuthal integral and angular norms.
            log_norm = (gammaln(n+4*l+3)-gammaln(n+1)-np.log(n+alpha)
                        -2*gammaln(alpha)-(8*l+6)*np.log(2))
            factor = -(2*l+1)*2.**(-2*l-1)*np.exp(-log_norm)/k
            radial = eval_gegenbauer(n[:, None], alpha, x)*(xw*(1-x)*(1-x*x)**l)
            polar = wm*eval_legendre(l, mu)
            source.append((radial[:, :, None]*polar).reshape(N, -1))
            shape = (a*radius/(a+radius)**2)**l/(a+radius)*eval_legendre(l, z/radius)
            target.append(factor[:, None]*eval_gegenbauer(n[:, None], alpha, y)*shape)
        self.source = np.vstack(source)
        self.target = np.vstack(target).T.copy()

    def apply(self, rho):
        return self.target @ (self.source @ rho.ravel())


def bulge_radius(R, z):
    return np.hypot(R, 2*z)


def bulge_shape(r):
    return np.exp(-(r/2.1)**2)/(1+r/.075)**1.8


def local_density(R, model, parts):
    """Intended midplane source density in Msun/pc^3, including radial terms."""
    stars_gas = sum(column(R, d)/(2000*d[2]) for d in parts)
    x = R/model["rh"]
    return stars_gas + model["bulge"]*bulge_shape(R) + model["halo"]/(x*(1+x)**2)


class Grid:
    """Mass-dependent potentials on the 0008 grid with extra 1.1 kpc probes."""
    def __init__(self, cfg, refine=1, order=30, quad=1):
        def axis(b):
            lo, hi, size = cfg["grid_kpc"][b]
            return np.linspace(lo, hi, 1+refine*(size-1))
        self.rs, self.zs = axis("R"), axis("z")
        self.dz = 1.e-4
        heights = np.r_[self.zs, 1.1-self.dz, 1.1+self.dz]
        self.R, self.z = (v.ravel() for v in np.meshgrid(self.rs, heights, indexing="ij"))
        self.r = np.hypot(self.R, self.z)
        self.G = cfg["G_pc"]/1000  # kpc (km/s)^2/Msun
        ro = cfg["ro_kpc"]
        bulge = Expansion(self.R, self.z, .1*ro, 20, 10)
        Rc, zc, _ = bulge.nodes
        self.unit_bulge = 1e9*self.G*bulge.apply(bulge_shape(bulge_radius(Rc, zc)))
        self.disk_basis = Expansion(self.R, self.z, 2.5*ro, order, order, quad)
        self.gas_cache = {}

    def disk(self, part):
        _, _, d, _, law = part
        rhs = residual(*self.disk_basis.nodes, part)
        analytic = 4*np.pi*column(self.r, part)*vertical(self.z, d, law)[1]
        return self.G*1e6*(self.disk_basis.apply(rhs)+analytic)

    def fields(self, model, profile="native", gas_factor=1.):
        phi = []
        for i, part in enumerate(disks(model, profile, gas_factor)):
            if i < 2:
                phi.append(self.disk(part))
            else:
                if part not in self.gas_cache:
                    self.gas_cache[part] = self.disk(part)
                phi.append(self.gas_cache[part])
        phi.append(self.unit_bulge*model["bulge"])
        a = model["rh"]
        phi.append(-4*np.pi*self.G*1e9*model["halo"]*a**3*np.log1p(self.r/a)/self.r)
        arrays = np.array(phi).reshape(6, len(self.rs), -1)
        kz = (arrays[:, :, -1]-arrays[:, :, -2]).sum(axis=0)/(2*self.dz)
        return np.ascontiguousarray(arrays[:, :, :-2]), kz
