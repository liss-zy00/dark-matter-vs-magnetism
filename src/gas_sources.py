"""
Entry point: ``python -m src.gas_sources`` (Test 5, second part: which sources carry the gas excess?).

Needs ``sources/gas_curves/rotation_data.csv`` from the data deposit of Nelson, Sofue & Williams 2026
(doi.org/10.5281/zenodo.20543192), which is not redistributed here.

Sources that used another Solar radius ``R0s`` and speed ``Θ0s`` were rescaled in the paper with

    V = V_s + Θ0 R/R0 − Θ0s R/R0s                                   (their eq. 3)

while ``R`` keeps its old value. At fixed distance ``R`` itself changes with the Solar radius, and so
does the factor ``R/R0`` of the line-of-sight term. ``rescaling_error`` measures what this leaves behind.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT))

DATA = ROOT / "sources" / "gas_curves" / "rotation_data.csv"
OUTPUT = ROOT / "results" / "gas_method"
R0, THETA0 = 8.13, 236.3
BINS = [(8, 10), (10, 12), (12, 14), (14, 16), (16, 18)]
# Source name in the file -> (group, R0s, Θ0s), from Tables 1 of the paper.
SOURCES = {
    "Reid 2019": ("masers", 8.15, 236), "Reid 2014": ("masers", 8.34, 240),
    "Honma": ("masers", 8.05, 238), "Hirota": ("masers", 7.92, 226.7),
    "Mroz": ("Cepheids and OB stars", 8.09, 233.6), "Zhou, X": ("Cepheids and OB stars", 8.0, 239),
    "Pont": ("Cepheids and OB stars", 8.5, 220), "Bobylevv OB": ("Cepheids and OB stars", 8, 234),
    "Bobylev O": ("Cepheids and OB stars", 8, 237), "Turbide": ("Cepheids and OB stars", 8.5, 220),
    "Sun": ("other gas, 2009 or later", 8.13, 236.3), "Sofue 2025": ("other gas, 2009 or later", 8.178, 235.1),
    "Bobylev SF": ("other gas, 2009 or later", 8.13, 236.3), "Sofue": ("other gas, 2009 or later", 8, 200),
    "hou  GMC": ("distance from an assumed curve", 8.5, 220),
    "Hou HII": ("distance from an assumed curve", 8.5, 220),
    "Clemens": ("gas, 1979-1993", 8.5, 220), "Blitz": ("gas, 1979-1993", 10, 250),
    "Merrifield": ("gas, 1979-1993", 7.9, 200), "Brand": ("gas, 1979-1993", 8.5, 220),
    "Fich": ("gas, 1979-1993", 8.13, 236.3),
}


def rescaled_speed(l, distance, speed, r0s, theta0s):
    """Radius and speed that eq. 3 gives for a cloud on a circular orbit of true speed ``speed``."""
    radius = np.sqrt(R0**2 + distance**2 - 2 * R0 * distance * np.cos(l))
    line_of_sight = R0 / radius * speed - THETA0  # V_LSR / sin l
    old_radius = np.sqrt(r0s**2 + distance**2 - 2 * r0s * distance * np.cos(l))
    old_speed = old_radius / r0s * (line_of_sight + theta0s)
    return old_radius, old_speed + THETA0 * old_radius / R0 - theta0s * old_radius / r0s


def rescaling_error(r0s, theta0s, speed=228.0):
    l, d = np.meshgrid(np.radians(np.r_[20:165:5.0]), np.arange(0.5, 14, 0.25))
    keep = np.abs(np.sin(l)) > 0.25
    radius, new = rescaled_speed(l[keep], d[keep], speed, r0s, theta0s)
    return [float((new - speed)[(radius >= a) & (radius < c)].mean()) for a, c in BINS]


def main() -> int:
    if not DATA.exists():
        print(f"Missing {DATA}: download it from doi.org/10.5281/zenodo.20543192")
        return 1
    t = pd.read_csv(DATA, encoding="utf-8-sig").iloc[:, [0, 1, 2, 3, 5]]
    t.columns = ["type", "r", "v", "err", "source"]
    t["source"] = t.source.str.strip().ffill()
    stars = t[t.type == "stars"].groupby("r").v.mean()
    smooth = np.poly1d(np.polyfit(stars.index, stars.values, 4))
    gas = t[t.type == "gas"].copy()
    gas["excess"] = gas.v - smooth(gas.r)
    unknown = set(gas.source) - set(SOURCES)
    if unknown:
        raise ValueError(f"sources without a group: {unknown}")
    gas["group"] = gas.source.map(lambda s: SOURCES[s][0])
    rows = []

    def add(name, g):
        row = dict(group=name, points=len(g))
        for a, c in BINS:
            e = g.excess[(g.r >= a) & (g.r < c)]
            row[f"{a}-{c} kpc"] = f"{e.mean():+.1f} ± {e.std() / np.sqrt(len(e)):.1f} ({len(e)})" if len(e) > 2 else "-"
        rows.append(row)

    add("all, as published", gas)
    for name, g in gas.groupby("group"):
        add(name, g)
    add("without 1979-1993 and assumed-curve sources", gas[~gas.group.isin(["gas, 1979-1993", "distance from an assumed curve"])])
    for name, g in gas.groupby("source"):
        add("   " + name, g)
    table = pd.DataFrame(rows)
    table.to_csv(OUTPUT / "gas_sources_summary.csv", index=False)
    print(table.to_string(index=False))
    print("\nleft behind by eq. 3 (km/s):")
    for old in sorted({s[1:] for s in SOURCES.values()}):
        print(old, np.round(rescaling_error(*old), 1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
