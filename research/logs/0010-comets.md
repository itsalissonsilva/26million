# Log 0010 — How much periodic torque survives one comet orbit?

- Date (UTC) 2026-12-12 · Status completed for a single-orbit response
- Depends on [0006](0006-landscape.md) and [0009](0009-tides.md), M04
- Run 63d7057 · [plan](0010-plan.md) · [config](../../configs/0010-comet-response.json) · [script](../../experiments/0010-comet-response/run.py) · [manifest](../../results/0010-comet-response/manifest.json)

## Question and physical model

Does travel time alone erase a tens-of-Myr modulation? [Heisler & Tremaine](https://doi.org/10.1016/0019-1035%2886%2990060-6) motivate the vertical tide, while [Rickman et al.](https://doi.org/10.1007/s10569-008-9140-y) and [Feng & Bailer-Jones](https://doi.org/10.1093/mnras/stv2222) show why an eventual population model needs encounters.

Consider a polar orbit with its apsidal line at 45° in the x,z plane. Let $X=\cos E-e$, $Y=\sqrt{1-e^2}\sin E$ in units of a, $x/a=(X-Y)/\sqrt2$, $z/a=(X+Y)/\sqrt2$. For vertical acceleration $-K(t)z$, the signed planar angular momentum satisfies $\dot h=-K(t)xz$. The torque weight on the Kepler ellipse is $w=(X^2-Y^2)(1-e\cos E)$ and the fraction of elapsed period $u=(E-e\sin E)/(2\pi)$. The static mean of w over eccentric anomaly is $5e^2/2$. With arrival at the next perihelion, a small sinusoidal fractional modulation of frequency f has complex transfer

$$
H(f)=\frac{\int_0^{2\pi} w(E)\exp[-2\pi i f P(1-u)]\,dE}
{\int_0^{2\pi}w(E)\,dE}.
$$

This computes the modulation of a signed kick relative to its static value. The kernel is symmetric in elapsed time, with a low-frequency lag of P/2. The orbital period P is Keplerian. Use one solar mass, q = 35 au, and 128 Gauss nodes. Compare with the elongated-orbit limit and a uniform weighting of the orbit. There is no sample of observed comets and no population fitted to the proposed period.

## Results and validation

| a (au) | Orbit (Myr) | 26.5 Myr amplitude retained | Lag (Myr, modulo probe period) |
| ---: | ---: | ---: | ---: |
| 10,000 | 1.00 | .999 | .50 |
| 20,000 | 2.83 | .990 | 1.41 |
| 50,000 | 11.18 | .850 | 5.59 |
| 75,000 | 20.54 | .558 | 10.27 |
| 100,000 | 31.62 | .194 | 15.81 |

The upper rows in semimajor axis are formal first-order results. Mixtures of normalized complex kicks with weight proportional to $a^{-1},1,a$ per log a transmit .841, .655 and .470 respectively in the elongated limit. The equal-log case lags by 2.98 Myr. The three choices illustrate sensitivity to weights and cancellation. They cannot be interpreted as bounds on the actual cloud.

For a direct check set $K=(\pi/41.3513)^2$ Myr⁻² from 0006, either constant or modulated by 10% at 26.5 Myr, starting at maximum. The modulation is deliberately large to check the solver. Integrate Sun plus vertical tide to the next perihelion by DOP853 in units a and 1/n with $n=2\pi/P$. The modulated linear kick differs from the integrated one by .13%, 1.04% and **15.12%** at 10, 20 and 50 thousand au. At 50,000 au the angular momentum reverses sign in this geometry and the next perihelion rises to about 201 au. The approximation cannot be relied upon for an injection count. Numerical differences under tolerance refinement are below 1.6 × 10⁻⁸ in units of $na^2$. Doubling quadrature order changes the sampled responses by less than 3 × 10⁻¹⁶.

[Single orbits](../../results/0010-comet-response/response.csv) · [Illustrative mixtures](../../results/0010-comet-response/mixtures.csv) · [Direct solutions](../../results/0010-comet-response/direct.csv) · [Numerical checks](../../results/0010-comet-response/metrics.json) · [Tests](../../tests/test_comet.py)

![Amplitude transfer and lag](../../results/0010-comet-response/transfer.png)

## Interpretation, reproduction and next question

C035–C036. One-orbit averaging alone permits transmission in the inner part of this grid. Geometry, angular momentum changes, depletion, stellar kicks and repeated returns can alter the answer. This pilot uses a prescribed sine and a vertical term only. It does not yet propagate the 0009 tensor or measure Earth impacts. Run `python -m experiments.0010-comet-response.run` from the [root](../../README.md). No random draws. Can a population with distributed orbital orientations and perihelia retain a coherent modulation of first passages into a specified loss cone?
