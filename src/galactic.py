"""Local Galactic dynamics. Distances in pc, velocities in km/s, times in Myr."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G = 4.30091727003628e-3  # pc (km/s)^2 per solar mass
K = 1.022712165045695  # pc/Myr per km/s
X, WEIGHT = np.polynomial.legendre.leggauss(80)
THETA = (X + 1) * np.pi/4


def radial_term(vc=234., radius=8.23, slope=-2.):
    """(1/R) d vc^2/dR in (km/s/pc)^2. R in kpc and slope in km/s/kpc."""
    return 2 * vc * slope / radius / 1e6


def rho_for_gap(gap, **kwargs):
    return ((np.pi/(K*np.asarray(gap)))**2 + radial_term(**kwargs)) / (4*np.pi*G)


def harmonic_gap(rho, **kwargs):
    nu2 = 4*np.pi*G*np.asarray(rho) - radial_term(**kwargs)
    if np.any(nu2 <= 0):
        raise ValueError("Unstable plane")
    return np.pi / (K * np.sqrt(nu2))


def logcosh(x):
    return np.logaddexp(x, -x) - np.log(2.)


def phi(z, rho, h, radial, sigma=0., thin=10.):
    return (4*np.pi*G * (rho*(2*h)**2 * logcosh(z/(2*h))
                          + sigma*thin * logcosh(z/(2*thin))) - .5*radial*z**2)


def kz(z, rho, h, radial, sigma=0., thin=10.):
    return (-2*np.pi*G*(4*rho*h*np.tanh(z/(2*h)) + sigma*np.tanh(z/(2*thin)))
            + radial*z)


def finite_gap(z, w, *params):
    """Half oscillation, turning amplitude and plane speed at constant radius."""
    energy = .5*w*w + phi(z, *params)
    amp = brentq(lambda x: phi(x, *params)-energy, 0., 1000., xtol=1e-11)
    # z = amp sin(theta) removes the turning-point singularity.
    u = amp*np.sin(THETA)
    speeds = np.sqrt(2*(energy-phi(u, *params)))
    answer = np.pi/2 * np.dot(WEIGHT, amp*np.cos(THETA)/speeds) / K
    if not np.isfinite(answer):
        raise ArithmeticError("Inspect quadrature")
    return answer, amp, np.sqrt(2*energy)


def direct_gap(z, w, *params):
    def rhs(t, y):
        return (K*y[1], K*kz(y[0], *params))
    t = solve_ivp(rhs, (0, 170), (z, w), method="DOP853", rtol=1e-11, atol=1e-12,
                  events=lambda t, y: y[0], max_step=1.)
    if not t.success or len(t.t_events[0]) < 2:
        raise ArithmeticError("Insufficient crossings")
    return np.diff(t.t_events[0])[0]


def razor_gap(plane_speed, background_nu, sigma):
    """Exact crossing gap in a harmonic background plus a razor-thin positive sheet."""
    return 2*np.arctan2(plane_speed*background_nu, 2*np.pi*G*sigma)/(background_nu*K)
