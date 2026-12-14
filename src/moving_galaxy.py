"""Prescribed, rotating Galactic potentials in the present inertial frame."""
from math import cos, erf, pi, sin, sqrt

import numpy as np

from src.orbit import C
from src.tidal_components import njit, weights

SERIES = ("x", "y", "z", "R", "h", "Rdot", "K", "normal", "Txx", "Txy", "Txz",
          "Tyy", "Tyz", "Tzz", "energy", "Lz", "inclination")


def parameters(cfg, rng=None):
    """Physical forward-time rates. The integration coordinate increases into the past."""
    def draw(pair):
        return pair[0] if rng is None else rng.normal(*pair)

    bar = cfg["bar"]
    p = {k: draw(bar[k]) for k in ("angle_deg", "speed", "slowing", "fast_speed")}
    p["rate"] = draw(cfg["tilt"]["rate"])
    return p


def scenario(cfg, p, name, r, vc):
    if name not in cfg["scenarios"]+["jacobi"]:
        raise ValueError(name)
    bar = cfg["bar"]
    alpha = bar["strong_fraction" if name == "strong" else "radial_fraction"]
    A = 0. if name in ("static", "tilt") else alpha*vc**2*r**3/3
    speed = p["fast_speed" if name == "fast" else "speed"]
    slowing = 0. if name in ("constant", "fast", "jacobi") else p["slowing"]
    tilt = 0. if name in ("static", "bar", "jacobi") else p["rate"]
    if name == "reverse":
        tilt *= -1
    fade = cfg["tilt"]["fade_myr"] if name == "fading" else 0.
    return np.array([A, np.deg2rad(p["angle_deg"]), C*speed, C*slowing/1000,
                     C*tilt, fade], dtype=float)


@njit
def orientation(t, model):
    A, angle, omega, slope, rate, tau = model
    if tau > 0:
        inc = -rate*.5*sqrt(pi)*tau*erf(t/tau)
        derivative = -rate*np.exp(-(t/tau)**2)
    else:
        inc, derivative = -rate*t, -rate
    return inc, derivative, angle-omega*t-.5*slope*t*t


@njit
def force(x, y, z, t, model, field, radial, height, work, H, read):
    """Inertial acceleration in kpc/Myr^2 and potential in (km/s)^2.

    If read, H contains the potential Hessian in instantaneous disk axes,
    including the exterior quadrupole. Its trace vanishes for the bar alone.
    """
    inc, di, phi = orientation(t, model)
    c, s = cos(inc), sin(inc)
    Y, Z = c*y+s*z, c*z-s*y
    R = sqrt(x*x+Y*Y)
    if R < 5.:
        raise ValueError("Outside exterior bar model")
    nx, ny = x/R, Y/R
    u, du, ddu, v, dv, ddv = work
    i = weights(R, radial, u, du, ddu)
    j = weights(abs(Z), height, v, dv, ddv)
    val = gr = gz = rr = rz = zz = 0.
    for m in range(6):
        a, b, d = field[i+m, -1], 0., 0.
        for n in range(6):
            f = field[i+m, j+n]
            a += f*v[n]
            b += f*dv[n]
            if read:
                d += f*ddv[n]
        val += u[m]*a
        gr += du[m]*a
        gz += u[m]*b
        if read:
            rr += ddu[m]*a
            rz += du[m]*b
            zz += u[m]*d
    gz *= np.sign(Z)
    rz *= np.sign(Z)
    cb, sb = cos(2*phi), sin(2*phi)
    mx, my = cb*x+sb*Y, sb*x-cb*Y
    q = x*mx+Y*my
    inv = 1./(R*R+Z*Z)
    k = model[0]*inv**2.5
    val -= k*q
    h = 5*k*q*inv
    ax = -C*C*(gr*nx-2*k*mx+h*x)
    ay = -C*C*(gr*ny-2*k*my+h*Y)
    az = -C*C*(gz+h*Z)
    if read:
        tt = gr/R
        H[0, 0], H[1, 1], H[2, 2] = rr*nx*nx+tt*ny*ny, rr*ny*ny+tt*nx*nx, zz
        H[0, 1], H[0, 2], H[1, 2] = (rr-tt)*nx*ny, rz*nx, rz*ny
        H[0, 0] -= 2*k*cb
        H[0, 1] -= 2*k*sb
        H[1, 1] += 2*k*cb
        pos, mp = (x, Y, Z), (mx, my, 0.)
        for a in range(3):
            for b in range(a, 3):
                H[a, b] += (h*(a == b)+10*k*inv*(mp[a]*pos[b]+pos[a]*mp[b])
                            -7*h*inv*pos[a]*pos[b])
                H[b, a] = H[a, b]
    return ax, c*ay-s*az, s*ay+c*az, val, R, Y, Z, inc, di


@njit
def integrate(ic, field, radial, height, model, dt, pad, end):
    """Both directions from the same present state, never from an inferred endpoint."""
    work = np.empty((6, 6))
    tensor = np.empty((3, 3))
    step = round(1./dt)
    samples = np.empty((end+2*pad+1, 17))
    trail = np.empty(((end+2*pad)*step+1, 2))
    for sign in (-1, 1):
        delta = sign*dt
        count = (pad if sign < 0 else end+pad)*step
        x, y, z = ic[0], 0., ic[1]
        vx, vy, vz = C*ic[2], -C*ic[3], -C*ic[4]
        for n in range(count+1):
            read = n % step == 0
            ax, ay, az, value, R, Y, Z, inc, di = force(
                x, y, z, n*delta, model, field, radial, height, work, tensor, read)
            if n:
                vx += .5*delta*ax
                vy += .5*delta*ay
                vz += .5*delta*az
            c, s = cos(inc), sin(inc)
            dr = (x*vx+Y*(c*vy+s*vz+di*Z))/R
            trail[pad*step+sign*n, 0] = Z
            trail[pad*step+sign*n, 1] = dr
            if read:
                # H_inertial = Rot_x(inc) H_disk Rot_x(inc)^T, T = -C² H.
                a, b, d = tensor[0, 0], tensor[0, 1], tensor[0, 2]
                e, f, g = tensor[1, 1], tensor[1, 2], tensor[2, 2]
                yy = c*c*e+s*s*g-2*c*s*f
                zz = s*s*e+c*c*g+2*c*s*f
                yz = s*c*(e-g)+(c*c-s*s)*f
                energy = value+.5*(vx*vx+vy*vy+vz*vz)/C**2
                lz = (x*vy-y*vx)/C
                k = pad+sign*(n//step)
                samples[k, 0:6] = (x, y, z, R, Z, dr)
                samples[k, 6:11] = (C*C*zz, C*C*g, -C*C*a, -C*C*(c*b-s*d), -C*C*(s*b+c*d))
                samples[k, 11:17] = (-C*C*yy, -C*C*yz, -C*C*zz, energy, lz, inc)
            vx += .5*delta*ax
            vy += .5*delta*ay
            vz += .5*delta*az
            x, y, z = x+delta*vx, y+delta*vy, z+delta*vz
    return samples, trail
