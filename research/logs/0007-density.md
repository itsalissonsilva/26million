# Log 0007 — How much restoring force would 26–27 Myr crossings require?

- Date (UTC) 2026-12-12 · Status completed for local models
- Depends on [0006](0006-landscape.md), M01 and M08
- Code a487d8e · [plan](0007-plan.md) · [config](../../configs/0007-density.json) · [script](../../experiments/0007-density/run.py) · [equations](../../src/galactic.py) · [manifest](../../results/0007-density/manifest.json)

## Question and assumptions

Can local gravity provide a 26–27 Myr **interval between crossings**? The full vertical period would be 52–54 Myr. The measured present-day height and velocity matter because a dense but thin sheet concentrates its force gradient close to the plane. See the [astrometric constraints](../astrophysics.md), [DR3 density estimate](https://arxiv.org/abs/2507.03742) and [EDR3 sheet analysis](https://arxiv.org/pdf/2105.14030).

## Derivation

At a stationary axisymmetric symmetry plane, cylindrical Poisson and the circular speed definition give

$$
\nabla^2\Phi=4\pi G\rho,\quad v_c^2=R\partial_R\Phi,\quad
D=\frac{1}{R}\frac{d v_c^2}{dR},\quad
\nu^2=\partial_z^2\Phi|_0=4\pi G\rho_0-D.
$$

Small oscillations have successive plane passages separated by $\Delta=\pi/\nu$ in consistent units. The inverted density is $[(\pi/\Delta)^2+D]/(4\pi G)$. A falling rotation curve reduces the required density slightly. Use $G=0.00430091727$ pc (km/s)² per solar mass and 1 km/s = 1.022712165 pc/Myr.

For finite amplitude at fixed R take a smooth density $\rho_0\operatorname{sech}^2(z/2h)$ plus an extra sheet with surface density $\Sigma$ and scale H. Approximate D as constant in height. In these local models

$$
\Phi(z)=4\pi G\left[4\rho_0 h^2\ln\cosh(z/2h)+\Sigma H\ln\cosh(z/2H)\right]-Dz^2/2.
$$

Set $E=W^2/2+\Phi(z_0)$ and solve $\Phi(A)=E$. Integrate $\Delta=2\int_0^A dz/\sqrt{2(E-\Phi(z))}$ using $z=A\sin\theta$ and 80 Gauss nodes. Use $z_0=20.8$ pc and $W=7.3$ km/s. In the limit of a razor-thin sheet in a harmonic background at **fixed plane speed** $v_*$, solve the forced oscillator in each half-plane. Its spacing is $(2/\nu)\arctan[v_*\nu/(2\pi G\Sigma)]$. This check isolates the finite impulse of a thin sheet. The main calculation instead fixes the present Solar state.

## Results

At 8.23 kpc and 234 km/s the inferred total density spans **0.2353–0.2604 solar masses per cubic parsec** across the specified periods and slopes. At 26.5 Myr it changes from .2444 to .2507 across slopes −4 to +2 km/s/kpc. At slope −2 and h = 200 pc the .10 density case moves from 41.35 to 41.67 Myr when finite amplitude is included. The turning height is 101 pc. The .086 and .119 density cases give 44.91 and 38.22 Myr. The full smooth scenario range is 37.60–49.36 Myr.

| Extra sheet H (pc) | Harmonic gap at Σ = 5 | Finite gap at Σ = 5 | Σ needed for 27 Myr |
| ---: | ---: | ---: | ---: |
| 1 | 11.36 | 35.50 | 14.16 |
| 10 | 27.73 | 35.63 | 14.76 |
| 20 | 32.57 | 36.12 | 17.35 |
| 50 | 37.06 | 37.88 | 30.61 |

Gaps in Myr and Σ in solar masses per square parsec. This table fixes smooth density .10, h = 200 pc and slope −2. Across the entire additional-sheet grid even the lowest required Σ for 27 Myr is 12.18, at H = 1 pc and density .12. For H = 20 pc and density .12 it is 14.88. The shortest finite gap at Σ = 5 is 32.92 Myr.

[Density inversion](../../results/0007-density/required.csv) · [Smooth grid](../../results/0007-density/smooth.csv) · [Thin disk grid](../../results/0007-density/thin.csv) · [Metrics](../../results/0007-density/metrics.json)

![Conditional disk requirements](../../results/0007-density/bounds.png)

## Uncertainty, checks and interpretation

The nine direct DOP853 comparisons differed from quadrature by at most 2.1 × 10⁻¹⁰ Myr. [Tests](../../tests/test_galactic.py) check signs and limiting behavior. Model error dominates. The ranges are scenario envelopes. Published bounds on Σ depend on the baryons and profile. Widmark et al. explicitly evaluate 20, 50 and 100 pc. The 1 pc example illustrates a limit outside their tabulated grid. A smooth total density plus an extra disk can double count matter, so this exercise is deliberately permissive. It cannot establish a universal confidence bound or exclude disk effects on tides.

**C029–C030.** Local gravity disfavors this particular rapid-crossing explanation. The harmonic approximation can falsely suggest viability for a very thin component. Changes of guiding radius and gravitational field are the next uncertainty.

## Reproduction

Run `python -m experiments.0007-density.run` from the [root](../../README.md). No random draws. [0008](0008-orbits.md) allows radial motion.
