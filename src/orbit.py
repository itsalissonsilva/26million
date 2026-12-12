"""Galactocentric initial conditions and time-reversible integration in kpc, Myr."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RectBivariateSpline

from src.galactic import G, K, logcosh
from src.records import digest, read_json

C = K / 1000  # km/s to kpc/Myr


def solar_draws(cfg):
    rng = np.random.default_rng(cfg["seed"])
    n = cfg["draws"]
    ref = cfg["reference"]
    values = {k: np.r_[ref[k], rng.normal(ref[k], sd, n)] for k, sd in cfg["sd"].items()}
    values["z_pc"] = np.r_[ref["z_pc"], rng.uniform(*cfg["z_pc_range"], n)]
    values["vphi"] = values["omega"]*values["R_kpc"]
    spec = cfg["smooth"]
    values["rho"] = np.r_[.1, rng.uniform(*spec["density_range"], n)]
    for key in ("vc", "slope"):
        values[key] = np.r_[spec[key][0], rng.normal(*spec[key], n)]
    return pd.DataFrame(values)


def initial(draws):
    zero = np.zeros(len(draws))
    pos = np.array([draws.R_kpc, zero, draws.z_pc/1000])
    # Positive integration time is lookback. Reverse all three velocities.
    vel = C*np.array([draws.U, -draws.vphi, -draws.W])
    return pos, vel


class GalacticField:
    """Axisymmetric potential interpolated only at nonnegative z, reflected for z < 0."""
    def __init__(self, name, stride=1):
        self.path = Path("data/processed/galactic") / (name + ".npz")
        meta = read_json(self.path.with_suffix(".json"))
        if digest(self.path) != meta["sha256"]:
            raise ValueError(f"Changed grid for {name}")
        with np.load(self.path) as d:
            r, z = d["R"][::stride], d["z"][::stride]
            self.s = RectBivariateSpline(r, z, d["phi"][::stride, ::stride], kx=5, ky=5)
            self.limits = r[0], r[-1], z[-1]
            acc = self.gradient(d["rc"], d["zc"])
            self.errors = [float(np.max(abs(f+d[key]))/np.max(abs(d[key])))
                           for f, key in zip(acc, ["fr", "fz"])]

    def gradient(self, r, z):
        """Return positive potential derivatives in (km/s)^2/kpc."""
        if r.min() < self.limits[0] or r.max() > self.limits[1] or abs(z).max() > self.limits[2]:
            raise ValueError("Trajectory left interpolation domain")
        return self.s.ev(r, abs(z), dx=1), self.s.ev(r, abs(z), dy=1)*np.sign(z)

    def value(self, r, z):
        return self.s.ev(r, abs(z))

    def hessian(self, r, z):
        # Local orthonormal axes R, azimuth, z. Only Rz is off diagonal.
        return (self.s.ev(r, abs(z), dx=2), self.s.ev(r, abs(z), dx=1)/r,
                self.s.ev(r, abs(z), dy=2), self.s.ev(r, abs(z), dx=1, dy=1)*np.sign(z))


class SmoothField:
    """Local analytic potential. Valid only near the Sun, not a global mass model."""
    def __init__(self, cfg, draws):
        self.r0 = cfg["reference"]["R_kpc"]
        self.h = cfg["smooth"]["h_pc"] / 1000
        self.rd = cfg["smooth"]["rd_kpc"]
        self.v = draws.vc.to_numpy()
        self.a = draws.slope.to_numpy()
        self.b = self.v-self.a*self.r0
        self.nu2 = 4*np.pi*G*1e6*draws.rho.to_numpy()-2*self.v*self.a/self.r0

    def vertical(self, r, z):
        return self.nu2*np.exp(-(r-self.r0)/self.rd)*(2*self.h)**2*logcosh(z/(2*self.h))

    def value(self, r, z):
        return (self.b**2*np.log(r/self.r0) + 2*self.a*self.b*(r-self.r0)
                + .5*self.a**2*(r**2-self.r0**2) + self.vertical(r, z))

    def gradient(self, r, z):
        return ((self.b+self.a*r)**2/r - self.vertical(r,z)/self.rd,
                self.nu2*np.exp(-(r-self.r0)/self.rd)*2*self.h*np.tanh(z/(2*self.h)))


def integrate(field, draws, end, step, disturbance=None):
    """Kick-drift-kick in Cartesian coordinates. Optional time-dependent perturbation."""
    p, v = initial(draws)
    n = round(end/step)
    if not np.isclose(n*step, end):
        raise ValueError("End time must be an integer number of steps")
    t = np.linspace(0, end, n+1)
    states = np.empty((6, n+1, len(draws)))
    states[:3,0], states[3:,0] = p, v

    def acc(p, time):
        x, y, z = p
        r = np.hypot(x, y)
        gr, gz = field.gradient(r,z)
        a = -C**2*np.array([gr*x/r, gr*y/r, gz])
        if disturbance is not None:
            a += disturbance(p,time)
        return a

    a = acc(p,0)
    for i in range(1,n+1):
        v += .5*step*a
        p += step*v
        a = acc(p,t[i])
        v += .5*step*a
        states[:3,i], states[3:,i] = p,v
    if not np.isfinite(states).all():
        raise ArithmeticError("Non-finite orbit")
    return t, states


def invariants(field, states):
    x, y, z, vx, vy, vz = states
    r = np.hypot(x,y)
    energy = .5*(vx**2+vy**2+vz**2)/C**2 + field.value(r,z)
    lz = x*vy-y*vx
    return dict(energy_change_over_vc2=np.max(np.abs(energy-energy[0])) / 234**2,
                fractional_Lz_change=np.max(np.abs(lz/lz[0]-1)))


def roots(t, y):
    """Linear zero interpolation, including exact interior hits only once."""
    i = np.flatnonzero((y[1:] >= 0) != (y[:-1] >= 0))
    return t[i] - y[i]*(t[i+1]-t[i])/(y[i+1]-y[i])


def summarize(t, states, window, band):
    stop = np.searchsorted(t, window, side="right")
    rows, every = [], []
    for j, s in enumerate(states.transpose(2,0,1)):
        x,y,z,vx,vy,vz = s[:,:stop]
        times = t[:stop]
        ages = roots(times,z)
        radial = roots(times,x*vx+y*vy)
        gaps = np.diff(ages)
        if len(gaps) < 3 or len(radial) < 2:
            raise ValueError("Insufficient complete intervals")
        seq = np.arange(len(ages))
        slope, phase = np.polyfit(seq, ages, 1)
        rms = np.mean(((ages-phase)/slope-seq)**2)**.5
        avg = gaps.mean()
        phi = -np.unwrap(np.arctan2(y,x))
        r = np.hypot(x,y)
        # Phase of successive (unsigned) passages in cycles at the end of the window.
        current = (window-ages[-1])/gaps[-1]
        rows.append(dict(draw=j, window_myr=window, crossings=len(ages), recent=ages[0],
                         gap=avg, gap_sd=np.std(gaps,ddof=1), shortest=gaps.min(), longest=gaps.max(),
                         vertical_myr=2*avg, radial_myr=2*np.mean(np.diff(radial)),
                         azimuth_myr=2*np.pi*window/phi[-1], height_pc=1000*max(abs(z)),
                         r_min=r.min(),r_max=r.max(), fit_gap=slope, timing_rms_cycles=rms,
                         gap_drift=gaps[-(len(gaps)//2):].mean()-gaps[:len(gaps)//2].mean(),
                         final_phase=current % 1, mean_in_band=band[0]<=avg<=band[1],
                         gaps_in_band=int(((gaps>=band[0]) & (gaps<=band[1])).sum())))
        every.extend(dict(draw=j, crossing=k+1, age_myr=age) for k,age in enumerate(ages))
    return pd.DataFrame(rows),pd.DataFrame(every)
