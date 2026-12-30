"""
Entry point: ``python -m src.gas_method`` (Test 5: which Milky Way rotation curve is off?).

Most gas curves use only the line-of-sight speed and a distance (Nelson, Sofue & Williams 2026, eq. 1):
``V = (R/R0) (V_LSR / (sin l cos b) + Θ0)``. A distance error moves ``R`` and ``V`` together, and more
sources scatter outward than inward because the disc thins out. Here the formula is applied to
Cepheids whose full 3D velocity is known, with distance errors added on purpose.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT))

from src.gas_vs_stars import DATA, calibrate, positions, velocities
from src.physics.birth_kick import claimed_excess

MASERS = ROOT / "sources" / "masers" / "reid_2019_masers.csv"
OUTPUT = ROOT / "results" / "gas_method"
BINS = [(8, 10), (10, 12), (12, 14), (14, 16), (16, 18)]
R0, THETA0 = 8.13, 236.3  # values used by Nelson et al. 2026


def line_of_sight_curve(l, b, v_lsr, distance, r0=R0, theta0=THETA0):
    """Radius (kpc) and rotation speed (km/s) from the line-of-sight speed alone, circular orbits assumed."""
    d = distance * np.cos(b)
    radius = np.sqrt(r0**2 + d**2 - 2 * r0 * d * np.cos(l))
    return radius, radius / r0 * (v_lsr / (np.sin(l) * np.cos(b)) + theta0)


def binned(radius, speed, keep):
    values = []
    for low, high in BINS:
        v = speed[keep & (radius >= low) & (radius < high)]
        values.append((len(v), v.mean() if len(v) > 2 else np.nan, v.std() / np.sqrt(len(v)) if len(v) > 2 else np.nan))
    return np.array(values).T


def main() -> int:
    s = pd.read_csv(DATA)
    s["overtone"] = s.pf.isna()
    s["logp"] = np.where(s.overtone, np.log10(s.p1_o / (0.716 - 0.027 * np.log10(s.p1_o))), np.log10(s.pf))
    colour = s.j_m - s.ks_m
    d_k, d_w = calibrate(s, s.ks_m, colour)[0], calibrate(s, s.w1mpro, colour)[0]
    d = np.where(np.isfinite(d_w), (d_k + d_w) / 2, d_k)
    vr, vphi, radius, _ = (np.asarray(q) for q in velocities(s, d))
    good = ((s.ruwe < 1.4) & (s.radial_velocity_error < 10) & (s.rv_nb_transits >= 8)
            & (abs(positions(s, d)[3]) < 2)).to_numpy() & (abs(vr) < 70) & (abs(vphi - 230) < 70)
    l, b = np.radians(s.l.to_numpy()), np.radians(s.b.to_numpy())
    v_lsr = s.radial_velocity.to_numpy() + (11.1 * np.cos(l) + 12.24 * np.sin(l)) * np.cos(b) + 7.25 * np.sin(b)
    middle = np.array([(a + c) / 2 for a, c in BINS])

    rows = []

    def add(case, values):
        rows.append(dict(case=case, **{f"{a}-{c} kpc": v for (a, c), v in zip(BINS, values)}))

    count, curve, error = binned(radius, vphi, good)
    add("Cepheids, full 3D motion (km/s)", curve); add("  error", error); add("  stars", count)

    m = pd.read_csv(MASERS)
    ml, mb = np.radians(m.l), np.radians(m.b)
    m["radial_velocity"] = m.vlsr - (10.27 * np.cos(ml) + 15.32 * np.sin(ml)) * np.cos(mb) - 7.74 * np.sin(mb)
    _, m_phi, m_radius, _ = (np.asarray(q) for q in velocities(m, 1 / m.parallax))
    precise = (m.parallax_error / m.parallax < 0.2).to_numpy() & (abs(m_phi - 230) < 60)
    m_count, m_curve, m_error = binned(m_radius, m_phi, precise)
    add("Masers (gas), full 3D motion (km/s)", m_curve); add("  error", m_error); add("  sources", m_count)

    add("Published gas excess over old stars (km/s)", claimed_excess(middle))
    for cut, clip in ((0.35, 100), (0.2, 100), (0.5, 100), (0.35, 60)):
        usable = good & (np.abs(np.sin(l)) > cut)
        true = binned(radius, vphi, usable)[1]
        for scatter in (0.0, 0.1, 0.15, 0.2, 0.3):
            rng, draws = np.random.default_rng(3), []
            for _ in range(60 if scatter else 1):
                r, v = line_of_sight_curve(l, b, v_lsr, d * np.exp(scatter * rng.normal(size=len(d))))
                draws.append(binned(r, v, usable & (np.abs(v - 230) < clip))[1])
            add(f"False excess, distance error {scatter:.0%} (|sin l|>{cut}, clip {clip})", np.nanmean(draws, 0) - true)
    table = pd.DataFrame(rows)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUTPUT / "gas_method_summary.csv", index=False, float_format="%.2f")
    print(table.to_string(index=False, float_format="%.1f"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
