# Classical Cepheids with Gaia DR4 velocities

`cepheids_gaia_dr4.csv`: 2 427 classical Cepheids (`DCEP`) with |b| < 8° and a Gaia DR4 radial velocity.

| Columns | Source |
|---|---|
| periods `pf`, `p1_o` (days), `mode_best_classification` | Gaia DR4 `vari_cepheid` |
| positions, parallax, proper motions, RUWE, radial velocity | Gaia DR4 `gaia_source` |
| `j_m`, `ks_m` (quality A or B) | 2MASS, matched through `gaiadr3.tmass_psc_xsc_best_neighbour` |
| `w1mpro` | AllWISE, matched through `gaiadr3.allwise_best_neighbour` |

Downloaded from the ESA Gaia Archive (TAP) on 30 December 2026. The infrared match uses DR3
identifiers, so sources whose identifier changed in DR4 are missing. This work has made use of data
from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and
Analysis Consortium (DPAC); of 2MASS (UMass, IPAC/Caltech, NASA, NSF); and of WISE (UCLA, JPL/Caltech, NASA).
