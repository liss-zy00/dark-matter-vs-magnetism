# Test 5: which Milky Way rotation curve is off, the gas or the stars?

**Answer: most likely the gas curve.** Gas whose full 3D motion is measured (masers) rotates like the
stars. With the published data file, the excess is found almost entirely in two groups of sources: papers
from 1979–1993, and clouds whose distance was computed by assuming the rotation speed. Without them it
drops from 26 to 8 km/s at 12–14 kpc and vanishes at 10–12 kpc.

[Nelson, Sofue & Williams 2026](https://arxiv.org/abs/2606.11872) find gas faster than old stars, increasingly
so with radius. Most gas curves use only the line-of-sight speed and a distance:
`V = (R/R0)(V_LSR/(sin l cos b) + Θ0)`. An overestimated distance raises `R` and `V` together, and more
sources scatter outward than inward because the disc thins out.

| km/s | 8–10 kpc | 10–12 | 12–14 | 14–16 | 16–18 |
|---|---:|---:|---:|---:|---:|
| Cepheids, full 3D motion | 231.7 ± 0.7 | 226.6 ± 0.7 | 228.1 ± 0.7 | 221.6 ± 0.7 | 218.3 ± 1.9 |
| Masers (gas), full 3D motion | 232.3 ± 1.9 | 229.5 ± 3.0 | 227.9 ± 3.6 | none | none |
| Published gas excess | 9.6 | 14.7 | 19.8 | 24.8 | 29.9 |
| **False** excess, same Cepheids, 10 % distance error | −2.7 | −0.8 | 5.2 | 11.6 | 21.0 |
| **False** excess, 20 % distance error | −5.4 | −1.7 | 5.2 | 19.5 | 35.4 |

The false excess survives other longitude and outlier cuts (`gas_method_summary.csv`).

- **Not all of the "gas" is gas.** In Table 1 of the paper, 412 of about 1 824 points are stars: 255 from
  Cepheid papers, 152 O and OB stars, 5 other young stars.
- **The old stars look slightly low, not wrong.** The Cepheids are 2–7 km/s above the linear fit of
  [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) to red giants. This test says nothing beyond 19 kpc.

## Source by source (published data file)

Mean excess over the old stars, km/s, with the number of points:

| Group | 10–12 kpc | 12–14 | 14–16 | 16–18 |
|---|---:|---:|---:|---:|
| All, as published | +12.9 (240) | +25.8 (218) | +30.6 (122) | +35.7 (79) |
| Gas, 1979–1993 | +24.9 (80) | +56.4 (49) | +72.7 (25) | +97.7 (14) |
| Distance from an assumed curve (Hou et al. 2009) | +27.0 (52) | +32.6 (62) | +41.8 (31) | +46.9 (16) |
| Masers | +4.0 (35) | +13.8 (16) | +13.9 (5) | – |
| Cepheids and OB stars | −8.1 (70) | +5.8 (89) | +4.4 (38) | +8.3 (16) |
| **Without the 1979–1993 and assumed-curve groups** | **−2.9 (108)** | **+7.8 (107)** | **+9.3 (66)** | **+14.3 (49)** |

**The Hou et al. points are circular.** 105 of the 125 molecular clouds and 32 of the 49 HII regions match
entries of [Hou, Han & Shi 2009](https://arxiv.org/abs/0903.0721) marked "Kout": only a kinematic distance,
that is, one computed from the line-of-sight speed and an assumed rotation curve (220 km/s flat, or Brand
& Blitz 1993). Turning such a distance back into a speed returns the assumption, not a measurement.
Predicting the speeds from the assumed curve alone gives a median of 252 km/s for the 105 clouds; the
file has 252, with 0.5 km/s of scatter. Shifting the file by 3 km/s leaves 7–20 chance matches.

**Old sources keep their old radii.** Equation 3 of the paper changes `V` to the new Solar speed but leaves
`R`, which also depends on the distance to the Galactic centre. For clouds truly at 228 km/s this alone leaves
+10 to +16 km/s for sources on the (8.5 kpc, 220 km/s) scale and about +50 to +70 for (10 kpc, 250 km/s).
It is a calculation for line-of-sight data at fixed distance; it was not checked against each old paper.

## Limits
- Only 13 and 7 masers lie at 10–12 and 12–14 kpc, and none beyond. Their distances come from parallax.
- The real distance errors of the 21 gas sources were not checked one by one. The published analysis assumes
  5 % in radius and no link between the errors of `R` and `V`; 10–20 % in distance is an assumption here.
- An excess of 8–14 km/s remains beyond 12 kpc in the cleaned sample. It includes 72 points of Sun et al.
  2015 that scatter by only 0.7 km/s, which suggests an assumed curve too. This was not confirmed.
- Several sources reuse the same clouds or masers, so the points are not independent.
- Cepheids stand in for the gas clouds. A different spread on the sky changes the size of the false excess.
- Correlated distance errors are a known problem of rotation curves. We found no earlier work applying them
  to this 2026 result, but a web search cannot prove there is none.

Reproduce: `python -m src.gas_method`; `python -m src.gas_sources` (needs the authors' file, see `src/gas_sources.py`). Masers: [Reid et al. 2019](https://arxiv.org/abs/1910.03357), Table 1.
