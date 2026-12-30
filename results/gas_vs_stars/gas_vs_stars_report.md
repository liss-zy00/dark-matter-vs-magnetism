# Test 4: does the gas really rotate faster than gravity allows?

**Answer: the young stars do not show it.** They carry 14 ± 4 % of the claimed excess in the baseline
fit, and at most about 40 % (95 %, worst case tried). The whole excess is excluded, if stars
inherit the velocity of the gas they form from.

## Question
[Nelson, Sofue & Williams 2026](https://arxiv.org/abs/2606.11872) find that Milky Way gas rotates faster
than old stars, by `2.54 R − 13.27` km/s (about 25 km/s at 15 kpc), and name magnetic fields as one
possible reason. Magnetic forces act on gas, not on stars. A star born from such gas is therefore too
fast for its orbit and first moves outward ([Battaner, Florido & Jimenez-Vicente 2002](https://arxiv.org/abs/astro-ph/0204073)).
At 15 kpc the full excess would give an outward motion of up to ~35 km/s about 75 Myr after birth.
Cepheids have ages of about 40–400 Myr, so they sample this motion.

## Method
- 1 133 Cepheids at 10–19 kpc with Gaia DR4 velocities.
- Distances from 2MASS and WISE brightness, calibrated on half of the good parallaxes. On the other
  half the median ratio to the parallax distance is 0.99–1.00, with 7 % scatter.
- Ages from the period ([Anderson et al. 2016](https://arxiv.org/abs/1604.05691)).
- One number is fitted: the share of the claimed excess seen as a change of velocity with age.
  The mean velocities at each radius are free, so no rotation curve is assumed.
- Errors come from resampling blocks of sky (8° × 1.5 kpc), because spiral arms move neighbours together.

## Result

| Case | Share of the claimed excess |
|---|---:|
| Baseline | 0.14 ± 0.04 |
| Radial motion only / rotation only | 0.15 ± 0.05 / 0.11 ± 0.06 |
| Ages halved / doubled | 0.05 ± 0.03 / −0.10 ± 0.09 |
| Age scatter 0.5 (largest value found) | 0.24 ± 0.07 |
| Distances −7 % / +7 % | 0.17 ± 0.05 / 0.11 ± 0.04 |
| Signal injected with exact orbits: 0.25 / 0.50 / 1.00 | 0.39 / 0.61 / 1.10 |

The injected signal is added on top of the real data, so 0.14 + injected is expected. All cases:
`gas_vs_stars_summary.csv`.

**Ordered field needed.** For the full excess, gas of 0.12 cm⁻³ at 15 kpc needs about 25 µG of ordered
azimuthal field; 13 % of the excess still needs about 9 µG. Measured regular fields in galaxies are
about 0.5–2.5 µG (README §4.1).

## What this does not show
- **The 14 % is not a detection.** It falls to 5–8 % with other ages, distances or Solar motion, and
  spiral arms can produce motions of this size.
- The test assumes stars keep the velocity of the large-scale gas. If dense clouds lose the support
  long before they form stars, the kick is weaker and the limit is looser.
- Cepheid ages are uncertain by about 50 % each. A common error of up to a factor 2 was tried.
- It limits any non-gravitational support of star-forming gas, not magnetism alone. It does not say
  why the published gas and old-star curves differ. Errors in either curve remain possible.
- We found no earlier use of Cepheid ages for this test, but a web search cannot prove there is none.
  [Monari 2026](https://arxiv.org/abs/2612.31334) uses Gaia DR4 Cepheids for the rotation curve, not for this question.

Reproduce: `python -m src.gas_vs_stars`.
