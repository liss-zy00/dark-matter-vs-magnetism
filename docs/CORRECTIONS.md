# Corrections made in December 2026

The first version of the pipeline estimated the field from Planck polarisation and reported much
larger numbers. A review found these problems, all now fixed:

| # | Problem | Fix |
|---|---|---|
| 1 | The Planck beam (5′) is 4.7–78 kpc at the galaxies' distances, wider than the disks, so it mostly measures the **Milky Way** | beam gate `fail_beam_unresolved`; the radio tests above measure the galaxy itself |
| 2 | Field strength in µG was set by the CMB anchor by construction | band test switched off on that path (`warn_b_anchored`) |
| 3 | One gradient per galaxy, so the "radial profile" was just 1/ρ_gas | Pearson shape test only where the field is resolved |
| 4 | The sign was ignored (absolute ratio) | signed coverage; outward forces count as negative |
| 5 | Free knobs (ionisation fraction 0.1–10 %, Δx) with the best-matching scenario selected | f_ion = 1 (gas is coupled), physical Δx, scenario fixed in advance |
| 6 | Stellar mass-to-light Υ = 1 made the gap negative in massive spirals | SPARC convention Υ_disk = 0.5, Υ_bulge = 0.7 |
| 7 | The total field was treated as if all of it were regular | regular/total ratio from Faraday-rotation measurements |
| 8 | Gas mass came from the formula for a sphere: about 32 % more gas than the SPARC catalogue, and often none near the edge | thin-disk inversion of `V_gas`, checked against the catalogue (mass ratio 0.95) |
| 9 | The sign of `V_gas` was dropped in the baryonic velocity (361 points in 48 galaxies, where the gas pulls outward) | sign kept |
| 10 | Test 3 applied the stellar mass-to-light ratio twice, so stars weighed about half of what they should | applied once |

Rows 8–10 were found after Tests 1–3 were first published here. They changed the numbers (field needed
12.2 → 10.4 µG; share from the regular field 0.2–0.4 → 0.4–0.7 %) but not the conclusions.

The outputs and texts from before these corrections are in [`archive/planck-version/`](../archive/planck-version/README.md).

[← Back to the overview](../README.md)
