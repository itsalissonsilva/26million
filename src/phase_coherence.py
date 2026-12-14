"""Local tidal phases and an independent crossing clock. Angles are in cycles."""
import numpy as np

from src.orbit import roots


def wrap(x):
    return (x+.5) % 1.-.5


def phase(x):
    return np.angle(x)/(2*np.pi)


def clock(t, path, lags):
    """Interpolated half-cycle advances, requiring actual bracketing events."""
    advances, counts = [], []
    for y in path.T:
        events = roots(t, y)
        if len(events) < 2:
            raise ValueError("Insufficient events for phase")
        a = np.interp(lags, events, np.arange(len(events))*.5, left=np.nan, right=np.nan)
        advances.append(a-a[0])
        counts.append(np.searchsorted(events, lags)-np.searchsorted(events, 0.))
    return 4*advances[0]-advances[1], *counts


def operator(fz, fr, width, modes):
    """Linear functional for the complex lower-sideband coefficient at window centre."""
    dt = np.arange(width+1)-width/2
    freq = [4*fz-fr]+[a*fz+b*fr for a, b in modes]
    angles = 2*np.pi*np.outer(dt, freq)
    X = np.column_stack([np.ones(len(dt)), dt/width, np.cos(angles), np.sin(angles)])
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    if s[-1] <= 1.e-12*s[0]:
        raise ValueError("Unresolved design")
    coef = ((vt[:, 2]-1j*vt[:, 2+len(freq)])/s) @ u.T
    return coef, s[0]/s[-1]


def project(tide, pad, centres, frequency, coeff):
    """Unit is percent of window mean. Common phase origin t=0."""
    width = len(coeff)-1
    windows = np.lib.stride_tricks.sliding_window_view(tide, len(coeff))
    x = windows[pad+centres-width//2]
    mean = x.mean(axis=1)
    if (mean <= 0.).any():
        raise ValueError("Invalid compression normalization")
    return (x @ coeff)*(100/mean)*np.exp(-2j*np.pi*centres*frequency)


def measure(data, trail, op, cfg, draw, dt):
    pad = cfg["padding_myr"]
    lags = np.arange(0, cfg["max_lag_myr"]+1, cfg["spacing_myr"])
    mix = 4*draw["fz"]-draw["fR"]
    t = np.arange(len(trail))*dt-pad
    advance, nz, nr = clock(t, trail, lags)
    short, wide = cfg["windows_myr"]
    def line(width, col):
        return project(data[:, col], pad, lags, mix, op[width][0])
    c, normal, alt = line(short, 6), line(short, 7), line(wide, 6)
    intervals = project(data[:, 6], pad, np.array([125, 375]), mix, op[250][0])
    whole = project(data[:, 6], pad, np.array([250]), mix, op[500][0])[0]
    return dict(c=c, normal=normal, wide=alt, clock=advance, nz=nz, nr=nr,
                intervals=intervals, whole=whole, minR=data[:, 3].min(), maxR=data[:, 3].max(),
                max_h_pc=1000*np.max(abs(data[:, 4])), max_z_pc=1000*np.max(abs(data[:, 2])))


def contrast(a, ref, draw, cfg, reference_frequency):
    """Static and prescribed histories are both anchored at the present."""
    lags = np.arange(0, cfg["max_lag_myr"]+1, cfg["spacing_myr"])
    mix = 4*draw["fz"]-draw["fR"]
    def drift(c):
        return phase(c*c[0].conjugate())
    def paired(key):
        return wrap(drift(a[key])-drift(ref[key]))
    c = a["c"]
    amp = abs(c)
    return dict(
        paired=paired("c"), normal=paired("normal"), wide=paired("wide"),
        own=drift(c), fixed=wrap(drift(c)+(mix-reference_frequency)*lags),
        clock=wrap(a["clock"]-ref["clock"]), clock_fixed=wrap(a["clock"]-reference_frequency*lags),
        clock_unwrapped=a["clock"]-ref["clock"], cross_delta=a["nz"]-ref["nz"],
        turns_delta=a["nr"]-ref["nr"], phase=phase(c), amp_pct=amp,
        static_error=wrap(phase(ref["c"])-draw["phase_rad"]/(2*np.pi)),
        weak=(np.minimum(amp, amp[0]) < cfg["tests"]["weak_relative_to_archive"]*draw["amp_pct"]),
        strength=np.sqrt(amp*amp[0]), axis_delta=wrap(paired("c")-paired("normal")),
        method_delta=wrap(paired("c")-paired("wide")))


def circular(d, w, limit):
    """Column-wise circular statistics. Unbracketed clocks never count as successes."""
    good = np.isfinite(d)
    wt = w*good
    x = np.where(good, d, 0.)
    total = wt.sum(axis=0)
    if (total <= 0).any():
        raise ValueError("Entire column unavailable")
    m = (wt*np.exp(2j*np.pi*x)).sum(axis=0)/total
    return abs(m), phase(m), (wt*(abs(wrap(x)) <= limit)).sum(axis=0)/w.sum(axis=0)
