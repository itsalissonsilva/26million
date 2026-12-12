# Log 0012 — Does the vertical profile determine sideband strength?

- Date (UTC) 2026-12-12 · Status completed for matched local fields
- Depends on [0011](0011-sideband.md), C037–C038 and M11
- Run 8b9ab4b · [plan](0012-plan.md) · [config](../../configs/0012-profile.json) · [script](../../experiments/0012-profile/run.py) · [manifest](../../results/0012-profile/manifest.json)

## Question and physical motivation

The reference combination amplitude in McMillan17 is much larger than in the local smooth field. [McMillan](https://doi.org/10.1093/mnras/stw2759) and [Cautun et al.](https://doi.org/10.1093/mnras/staa1017) include exponential stellar components in their [galpy models](https://docs.galpy.org/en/v1.12.1/tutorials/potentials/milky_way_potentials.html). A cusp in vertical density can introduce higher even harmonics. Can profile shape alone generate large differences in a controlled model?

## Matched comparison

Retain the 0008 smooth field's radial potential and reference orbit initial state. At each radius put $B=\nu_*^2\exp[-(R-R_*)/R_d]$, $u=|z|/L$. Compare vertical potentials $BL^2\ln\cosh u$ and $BL^2(u+e^{-u}-1)$. The corresponding vertical curvatures are $B\operatorname{sech}^2 u$ and $B e^{-u}$. Both equal B at zero and integrate to 2BL over all heights. This matches the integrated **vertical curvature** at a given L. Full three-dimensional density also includes radial derivatives. This is not a matched fit to observed surface masses.

For a sinusoidal vertical displacement $z=A\sin\theta$ let $b=A/L$. In units of B the fourth cosine coefficient in $e^{-b|\sin\theta|}$ starts at $4b/(15\pi)$ from the Fourier expansion of the absolute sine. For the smooth profile $\operatorname{sech}^2 u=1-u^2+2u^4/3+\cdots$, so the same coefficient starts at $b^4/12$. The cusp therefore supplies a much larger carrier at small b. This argument alone gives no radial sideband amplitude.

Use the static 4 Gyr numerical experiment in 0011, re-integrate both potentials, then evaluate each curvature on the other trajectory to isolate the field measurement. Measure each sideband at that orbit's own $4f_z-f_R$. No new fitting or randomness.

## Results

| L (pc) | Smooth period (Myr) | Exponential period (Myr) | Smooth amplitude | Exponential amplitude |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 31.22 | 35.64 | 4.476% | 6.396% |
| 200 | 27.80 | 30.63 | .320% | 2.384% |
| 300 | 27.18 | 29.21 | .0644% | 1.401% |
| 400 | 26.97 | 28.54 | .0205% | .986% |
| 600 | 26.82 | 27.90 | .0040% | .614% |

At 400 pc the own-frequency amplitudes differ by about **48 times**. With the trajectory fixed to the smooth solution, swapping only the curvature changes .0205% to .946% at the same frequency. Evaluating the smooth curvature on the exponential orbit gives .0297%. Both the sampled force law and the orbital period matter. Pairs are matched within rows only.

[Profiles, exchanged curvature and step checks](../../results/0012-profile/profiles.csv) · [Fourier coefficients](../../results/0012-profile/fourier.csv) · [Metrics](../../results/0012-profile/metrics.json)

![Vertical profile sensitivity](../../results/0012-profile/profile.png)

## Validation and interpretation

The L = 400 pc smooth calculation reproduces the corresponding 0011 result. At b = .02 the measured fourth coefficients .00169756 and 1.3329 × 10⁻⁸ agree with leading theory to within .05%. [Tests](../../tests/test_profile.py) check both forces against potential differences. Halving the step changes the largest measured fractional amplitude by at most .000014 in absolute units and periods by less than .00036 Myr. Energy variation divided by 234² is below 1.8 × 10⁻⁶. Profile variation dominates numerical error.

C039–C040. This design shows how a high harmonic can be magnified by a cusp. It does not isolate which component produces the line in the published multicomponent models or establish an actual cusp. The main uncertainty for the tidal signal is now the shape of vertical gravity over the first ∼100 pc and how it varies with radius. No enhancement of extinction risk follows.

## Reproduction and next question

Run `python -m experiments.0012-profile.run` from the [root](../../README.md) after 0008 and 0011. Quantify how much of the fourth harmonic remains under observationally constrained mixtures of smooth stellar, gas and halo components with a range of core thicknesses.
