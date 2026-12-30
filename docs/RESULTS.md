# Results in full

Every number behind the summary in the overview.

## Measured fields

- Total field at the outer edge of the radio data: median **7.8 µG**, with a scale length of
  ~13–57 kpc (median 29 kpc).
- Regular / total field (Faraday rotation, 6 galaxies): median **0.11**, range 0.03–0.39. In
  energy, the regular field is only about **1 %** of the magnetic energy.
- M31 and M33: regular field ~2 µG, measured only out to ~14 kpc (M31) and ~7.5 kpc (M33). There
  are no measurements of the regular field at 20–40 kpc, where the dark matter dominates.

## Test 1 — resolved field (9 profiles, 7 galaxies)

| Geometry | Median coverage | Sign |
|---|---:|---|
| Pressure only | −5.0 % | outward (worse) in 8 of 9 |
| Azimuthal (total field treated as ordered) | +6.3 % | inward in 9 of 9 |
| Isotropic tangled | −1.7 % | outward in 8 of 9 |

## Test 2 — required field (173 of 175 galaxies with a positive outer gap)

| Quantity | Median (p16–p84) |
|---|---|
| Field needed to close the gap at the last radius, whole disk | **10.4 µG** (5.0–18.1) |
| Field needed, outer disk only | **8.3 µG** (4.1–14.0) |
| Same with the theory's own spherical gas density | 4.5 µG (dilutes the disk; too low) |
| Alfvén speed the field would need, `√(gap·r)` | **86 km/s** (47–155), against ~10 km/s observed |
| Magnetic energy needed / turbulent gas energy | **73×** (22–241) |

**Share of the outer-disk gap** explained by a typical measured field (7.8 µG):

| Field in the outer disk | Total field | Regular only | Regular + tangled |
|---|---:|---:|---:|
| Held constant out to the last radius (upper bound) | 57 % | **0.7 %** | 0.7 % |
| Decaying as measured | 28 % | **0.4 %** | **−4.8 %** |
| Same, with the largest measured regular/total ratio (0.39) | — | 4.3–9.2 % | 0.5–9.2 % |

Inside the radio range, with each galaxy's own measured profile, the regular field explains
0.02–0.9 % of the gap (0.2–11 % with ratio 0.39).

Full tables per galaxy: [`results/required_field/required_field_report.md`](../results/required_field/required_field_report.md),
[`results/required_field_ratio039/required_field_report.md`](../results/required_field_ratio039/required_field_report.md),
[`results/resolved_field/resolved_field_report.md`](../results/resolved_field/resolved_field_report.md).

## Test 3 — photon mass (172 galaxies)

| Quantity | Field scale as measured | Field scale set by galaxy size |
|---|---:|---:|
| ξ needed to close the gap, median (p16–p84) | 4.4 (2.6–7.4) | 3.9 (2.1–6.6) |
| Scatter between galaxies beyond the errors | 0.20 dex | 0.23 dex |
| Galaxies where the median ξ matches the gap within a factor 2 | 51 % | 43 % |
| **Largest share of the gap before the gas layer collapses**, median | **3.1 %** | **4.9 %** |

For *l* = 1–50 pc the required mass would be about 10⁻²⁴–10⁻²³ eV, far below the secure limit of
10⁻¹⁸ eV, so that limit does not exclude it. It is above the stronger galactic bound of
~10⁻²⁷–10⁻²⁶ eV (Yamaguchi 1959; Chibisov 1976; [Adelberger, Dvali & Gruzinov](https://arxiv.org/abs/hep-ph/0306245)),
which [Goldhaber & Nieto](https://arxiv.org/abs/0809.1003) regard as not established. That bound already
rests on the argument used here: the gas must hold up against the negative pressure. Ryutov et al.
also note that the pull could make the disk too thin. What this test adds is the number for each
SPARC galaxy, as a share of its gap. The vertical squeeze is the stronger objection. It
assumes isotropic tangling, as the model does; a field with a much smaller vertical stress would
evade it. Reports: [`results/photon_mass/photon_mass_report.md`](../results/photon_mass/photon_mass_report.md),
[`results/photon_mass_size_scale/photon_mass_report.md`](../results/photon_mass_size_scale/photon_mass_report.md).

## Test 4 — gas against stars in the Milky Way (1 133 Cepheids)

The Cepheids carry **14 ± 4 %** of the claimed excess, and at most ~40 % in the worst case tried. The
whole excess is excluded, if stars inherit the velocity of their gas. The 14 % is not a detection:
spiral arms can produce it. The full excess would also need ~25 µG of ordered field at 15 kpc.
Report: [`results/gas_vs_stars/gas_vs_stars_report.md`](../results/gas_vs_stars/gas_vs_stars_report.md).

## Test 5 — which curve is off, the gas or the stars?

Most likely the gas curve. Masers with full 3D motion rotate like the Cepheids. In the published data file
the excess comes almost entirely from papers of 1979–1993 and from clouds whose distance was computed by
assuming the rotation speed. Without them it drops from 26 to 8 km/s at 12–14 kpc.
Part of the rest may be a mismatch of conventions: Θ0 = 236.3 km/s goes with a Solar motion of 12.2 km/s, but
radio V_LSR normally uses 15.3 km/s. If the sources follow that standard, this alone adds 4–7 km/s at 10–18 kpc.
Report: [`results/gas_method/gas_method_report.md`](../results/gas_method/gas_method_report.md).

[← Back to the overview](../README.md)
