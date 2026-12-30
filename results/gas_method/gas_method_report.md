# Test 5: which Milky Way rotation curve is off, the gas or the stars?

**Answer: most likely the gas curve.** Gas whose full 3D motion is measured (masers) rotates like the
stars. Beyond 14 kpc, distance errors of 10–20 % in the usual gas method create a false excess about as
large as the published one. Between 10 and 14 kpc they do not, and the cause there is still open.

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

## Limits
- Only 13 and 7 masers lie at 10–12 and 12–14 kpc, and none beyond. Their distances come from parallax.
- The real distance errors of the 21 gas sources were not checked one by one. The paper calls the quoted
  errors "a few per cent"; 10–20 % is an assumption here. The published data files were not used.
- Cepheids stand in for the gas clouds. A different spread on the sky changes the size of the false excess.
- Correlated distance errors are a known problem of rotation curves. We found no earlier work applying them
  to this 2026 result, but a web search cannot prove there is none.

Reproduce: `python -m src.gas_method`. Masers: [Reid et al. 2019](https://arxiv.org/abs/1910.03357), Table 1.
