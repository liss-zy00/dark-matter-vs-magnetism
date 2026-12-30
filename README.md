# Dark matter vs magnetism

**Can magnetic fields replace dark matter in galaxies? No: they explain about 0–1 % of the missing pull.**

Stars and gas at the edge of spiral galaxies orbit too fast for the matter we can see. The usual explanation
is dark matter. This project tests another idea, that part of the pull is magnetic, using public data for
175 galaxies. It was built so that a "no" would be as clear as a "yes".

![Share of the missing pull explained by magnetism](docs/figures/summary.png)

## Findings

| # | Question | Answer | Details |
|---|---|---|---|
| 1 | Do the fields measured by radio telescopes pull gas inward? | Barely. The tangled part, which dominates, pushes outward | [Test 1](docs/RESULTS.md#test-1--resolved-field-9-profiles-7-galaxies) |
| 2 | How strong would the field have to be? | 8–10 µG of *ordered* field in the outer disk. Measured: 0.5–2.5 µG | [Test 2](docs/RESULTS.md#test-2--required-field-173-of-175-galaxies-with-a-positive-outer-gap) |
| 3 | Would a photon with a tiny mass rescue the idea? | No. The gas disk would collapse after closing 3–5 % of the gap | [Test 3](docs/RESULTS.md#test-3--photon-mass-172-galaxies) |
| 4 | Do young Milky Way stars remember faster, magnetically supported gas? | No. They carry 14 ± 4 % of the claimed excess, which spiral arms can also produce | [Test 4](results/gas_vs_stars/gas_vs_stars_report.md) |
| 5 | Why does Milky Way gas seem to outrun the stars? | Most likely the gas distances: the excess comes mainly from 1979–1993 papers and from distances that assume the answer | [Test 5](results/gas_method/gas_method_report.md) |

**What is still open.** Nobody has measured the ordered field at 20–40 kpc, where dark matter dominates. If it
stayed at ~3 µG out there, the share would rise to ~9 %. LOFAR and SKA can settle this, and the code only
needs the new numbers.

**How new is this?** The conclusion agrees with work since the 1990s
([Sánchez-Salcedo & Reyes-Ruiz 2004](https://arxiv.org/abs/astro-ph/0402022),
[Elstner, Beck & Gressel 2014](https://arxiv.org/abs/1407.6998)). We found no earlier study that computes the
minimum field for the full SPARC sample and separates the ordered field, but a web search cannot prove there is none.

## Find what you need

| You want | Go to |
|---|---|
| Every number, with ranges | [docs/RESULTS.md](docs/RESULTS.md) |
| Equations and method | [docs/METHODS.md](docs/METHODS.md), full theory in [docs/THEORY.md](docs/THEORY.md) |
| Values for one galaxy | CSV files in [`results/`](results/README.md) |
| Input data and their sources | [`sources/`](sources/README.md) |
| What was wrong before and got fixed | [docs/CORRECTIONS.md](docs/CORRECTIONS.md) |
| The first version, kept for the record | [`archive/planck-version/`](archive/planck-version/README.md) (its numbers are superseded) |

## Reproduce

```bash
python -m venv .venv && . .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt                   # healpy is only for the old Planck path and does not build on Windows
python -m pytest tests -q

python -m src.resolved_field                      # Test 1
python -m src.required_field                      # Test 2
python -m src.photon_mass                         # Test 3
python -m src.gas_vs_stars                        # Test 4
python -m src.gas_method                          # Test 5
```

Everything the five tests need is in `sources/`, except the gas-curve deposit of
[Nelson, Sofue & Williams](https://doi.org/10.5281/zenodo.20543192) used by Test 5, which must be downloaded.

## Data

| Data | Source |
|---|---|
| Rotation curves, 175 galaxies (SPARC) | Lelli, McGaugh & Schombert 2016, AJ 152, 157 |
| Radio field profiles, 18 galaxies (7 usable) | listed row by row in [`b_field_profiles.csv`](sources/radio_synchrotron/b_field_profiles.csv) |
| Ordered-field share, 6 galaxies | [`regular_field_ratios.csv`](sources/radio_synchrotron/regular_field_ratios.csv) |
| 2 427 classical Cepheids | Gaia DR4, 2MASS, WISE; see [`sources/cepheids/`](sources/cepheids/README.md) |

## Limits

- Only 7 galaxies have a usable radio field profile, and only 6 have a measured ordered share.
- The share for the other galaxies assumes a typical measured field (7.8 µG).
- This is an independent project. It has not been peer reviewed.

## Cite and reuse

See [CITATION.cff](CITATION.cff). Code under the [MIT licence](LICENSE); input catalogues keep their own terms, so cite them too.

*Formerly named "Umbra".*
