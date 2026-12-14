"""Quintic tensor splines, a batch-friendly orbit loop and coherent projections."""
from math import factorial

import numpy as np
from scipy.interpolate import make_interp_spline

from src.orbit import C, roots

try:
    from numba import njit
except ImportError:  # Unit tests of individual interpolation calls need only NumPy.
    def njit(fun):
        return fun


def axis(x):
    """Coefficient transform and local polynomials for not-a-knot splines."""
    sp = make_interp_spline(x, np.eye(len(x)), k=5)
    knots = sp.t[5:-5].copy()
    from scipy.interpolate import BSpline
    basis = BSpline(sp.t, np.eye(len(x)), 5)
    coeff = np.empty((len(knots)-1, 6, 6))
    for p in range(6):
        a = basis(knots[:-1], nu=p)/factorial(p)
        for i, row in enumerate(a):
            coeff[i, :, p] = row[i:i+6]
    return sp.c.copy(), (knots, coeff)


@njit
def weights(x, spec, w, dw, d2):
    knots, poly = spec
    if x < knots[0] or x > knots[-1]:
        raise ValueError("Outside fitted grid")
    i = min(len(knots)-2, np.searchsorted(knots, x, side="right")-1)
    y = x-knots[i]
    for j in range(6):
        a, b, c, d, e, f = poly[i, j]
        w[j] = a+y*(b+y*(c+y*(d+y*(e+y*f))))
        dw[j] = b+y*(2*c+y*(3*d+y*(4*e+y*5*f)))
        d2[j] = 2*c+y*(6*d+y*(12*e+y*20*f))
    return i


@njit
def evaluate(r, z, fields, radial, height, work, out, read):
    """Return total potential, gradient, and optionally individual zz curvatures."""
    u, du, ddu, v, dv, ddv = work
    i = weights(r, radial, u, du, ddu)
    j = weights(abs(z), height, v, dv, ddv)
    val = gr = gz = 0.
    for m in range(6):
        a = fields[0, i+m, -1]
        b = 0.
        for n in range(6):
            t = fields[0, i+m, j+n]
            a += t*v[n]
            b += t*dv[n]
        val += u[m]*a
        gr += du[m]*a
        gz += u[m]*b
    if read:
        for k in range(len(fields)):
            h = 0.
            for m in range(6):
                a = 0.
                for n in range(6):
                    a += fields[k, i+m, j+n]*ddv[n]
                h += a*u[m]
            out[k] = C**2*h
    return val, gr, gz*np.sign(z)


@njit
def evolve(ic, fields, radial, height, count, dt, stride):
    """Cartesian velocity Verlet. t increases backwards, velocities are reversed."""
    x, z, U, vphi, W = ic
    y, vx, vy, vz = 0., C*U, -C*vphi, -C*W
    path = np.empty((count+1, 3))
    tide = np.empty((count//stride+1, len(fields)))
    work = np.empty((6, 6))
    e0 = l0 = de = dl = 0.
    for k in range(count+1):
        r = np.sqrt(x*x+y*y)
        val, gr, gz = evaluate(r, z, fields, radial, height, work, tide[k//stride], k%stride==0)
        scale = -.5*dt*C**2
        ax, ay, az = scale*gr*x/r, scale*gr*y/r, scale*gz
        if k:
            vx, vy, vz = vx+ax, vy+ay, vz+az
        energy = val+.5*(vx*vx+vy*vy+vz*vz)/C**2
        lz = x*vy-y*vx
        if k == 0:
            e0, l0 = energy, lz
        de = max(de, abs(energy-e0)/234**2)
        dl = max(dl, abs(lz/l0-1))
        path[k, 0], path[k, 1], path[k, 2] = r, z, x*vx+y*vy
        vx, vy, vz = vx+ax, vy+ay, vz+az
        x, y, z = x+dt*vx, y+dt*vy, z+dt*vz
    return path, tide, de, dl


class Interpolator:
    def __init__(self, grid):
        self.left, self.radial = axis(grid.rs)
        self.right, self.height = axis(grid.zs)

    def coefficients(self, phi):
        # Separate the large z-independent offset before taking small derivatives.
        plane = phi[:, :, :1]
        fields = np.concatenate([self.left @ (phi-plane) @ self.right.T,
                                 self.left @ plane], axis=2)
        return np.ascontiguousarray(np.concatenate([fields.sum(axis=0, keepdims=True), fields]))

    def probe(self, r, z, fields):
        out = np.empty(len(fields))
        val, gr, gz = evaluate(float(r), float(z), fields, self.radial, self.height,
                               np.empty((6, 6)), out, True)
        return val, gr, gz, out


def rates(t, path):
    def freq(y):
        times = roots(t, y)
        if len(times) < 5:
            raise ValueError("Too few turning points")
        return .5/np.polyfit(np.arange(len(times)), times, 1)[0]
    return freq(path[:, 1]), freq(path[:, 2])


def phasors(t, y, freq):
    """One common normalization. Column 0 is independently evaluated total K."""
    w = np.hanning(len(t))
    w /= w.sum()
    mean = w @ y
    if not (np.isfinite(y).all() and abs(mean[0]) > 1e-12):
        raise ValueError("Undefined normalization or missing samples")
    waves = np.exp(-2j*np.pi*np.outer(np.atleast_1d(freq), t))
    return (waves*(2*w/mean[0])) @ (y-mean), mean


def interference(c):
    power = abs(c[0])**2
    if power < 1e-24:
        raise ValueError("Cannot attribute a null signal")
    v = c[1:]
    incoherent = np.vdot(v, v).real
    pairs = 2*np.triu((v[:, None]*v.conj()).real, 1)
    return dict(power=power, incoherent=incoherent, pairs=pairs,
                relative_cross=pairs.sum()/incoherent, coherence=abs(c[0])/abs(v).sum(),
                shares=(v*c[0].conjugate()).real/power,
                closure=abs(c[0]-v.sum())/abs(c[0]),
                power_error=abs(incoherent+pairs.sum()-power)/power)
