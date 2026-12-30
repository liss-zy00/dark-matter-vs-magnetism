"""Entry point: ``python -m src.gas_vs_stars`` (Test 4: birth kick of young stars, Gaia DR4 Cepheids)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT))

from src.physics.birth_kick import (
    claimed_excess,
    kick_pattern,
    orbit_from_birth,
    required_azimuthal_field,
)

DATA = ROOT / "sources" / "cepheids" / "cepheids_gaia_dr4.csv"
OUTPUT = ROOT / "results" / "gas_vs_stars"
SUN_RADIUS = 8.277  # kpc, GRAVITY 2021
SUN_MOTION = (11.1, 248.5, 7.25)  # km/s: toward the centre, along rotation (Sgr A*), toward the north
METAL_GRADIENT = -0.0527  # dex/kpc, Ripepi et al. 2022
RNG = np.random.default_rng(20261230)


def positions(s: pd.DataFrame, d):
    """Galactocentric x, y, cylindrical radius and height (kpc) for distances ``d``."""
    l, b = np.radians(s.l), np.radians(s.b)
    x, y = SUN_RADIUS - d * np.cos(b) * np.cos(l), d * np.cos(b) * np.sin(l)
    return x, y, np.hypot(x, y), d * np.sin(b)


def velocities(s: pd.DataFrame, d, sun=SUN_MOTION):
    """Galactocentric outward and rotation velocities (km/s), radius (kpc) and azimuth."""
    ra, dec, l, b = (np.radians(s[c]) for c in ("ra", "dec", "l", "b"))
    ra_p, dec_p = np.radians([192.85948, 27.12825])
    c1 = np.sin(dec_p) * np.cos(dec) - np.cos(dec_p) * np.sin(dec) * np.cos(ra - ra_p)
    c2 = np.cos(dec_p) * np.sin(ra - ra_p)
    norm = np.hypot(c1, c2)
    vl = 4.74047 * d * (c1 * s.pmra + c2 * s.pmdec) / norm
    vb = 4.74047 * d * (-c2 * s.pmra + c1 * s.pmdec) / norm
    rv = s.radial_velocity
    u = rv * np.cos(b) * np.cos(l) - vl * np.sin(l) - vb * np.sin(b) * np.cos(l) + sun[0]
    v = rv * np.cos(b) * np.sin(l) + vl * np.cos(l) - vb * np.sin(b) * np.sin(l) + sun[1]
    x, y, radius, _ = positions(s, d)
    return (-u * x + v * y) / radius, (v * x + u * y) / radius, radius, np.arctan2(y, x)


def calibrate(s: pd.DataFrame, magnitude, colour, zero_point=None):
    """Infrared period-luminosity distances fitted to half of the good parallaxes, checked on the rest."""
    usable = np.isfinite(magnitude + colour) & (s.parallax / s.parallax_error > 12)
    index = np.where(usable)[0]
    train, test = index[::2], index[1::2]
    d = np.full(len(s), 4.0)

    def modulus(p):
        feh = 0.04 + METAL_GRADIENT * (positions(s, d)[2] - SUN_RADIUS)
        return magnitude - p[2] * colour - (p[0] + p[1] * (s.logp - 1) - 0.45 * feh)

    def shift(p):
        return p[3] if zero_point is None else zero_point

    p = np.array([-6.0, -3.3, 0.5, 0.0])
    for _ in range(6):
        def residual(q):
            model = 10 ** (-(modulus(q) - 10) / 5)
            return ((s.parallax + shift(q) - model) / np.hypot(s.parallax_error, 0.08 * model)).to_numpy()[train]
        p = least_squares(residual, p, loss="soft_l1").x
        d = np.nan_to_num(np.clip(10 ** ((modulus(p) - 10) / 5), 0.1, 60), nan=5.0)
    d = np.where(np.isfinite(magnitude + colour), d, np.nan)
    ratio = ((s.parallax + shift(p)) * d).to_numpy()[test]
    return d, dict(intercept=p[0], slope=p[1], colour=p[2], zero_point=shift(p), check=np.median(ratio),
                   scatter=1.48 * np.median(abs(ratio - np.median(ratio))), n_check=len(test))


def ages(s: pd.DataFrame, radius):
    """Period-age relation with average rotation (Anderson et al. 2016, Table 4), Myr."""
    log_p1 = np.log10(s.p1_o)
    solar = np.where(s.overtone, -0.633 * log_p1 + 8.406, -0.592 * s.logp + 8.476)
    poor = np.where(s.overtone, -0.825 * log_p1 + 8.651, -0.665 * s.logp + 8.628)
    weight = np.clip(-(0.04 + METAL_GRADIENT * (radius - SUN_RADIUS)) / 0.37, 0, 1.3)
    return 10 ** (solar + weight * (poor - solar) - 6)


def fit_share(vr, vphi, radius, pattern_r, pattern_phi, use="both"):
    """Share of the claimed excess, with free quadratic mean V_R(R) and V_φ(R)."""
    x = (radius - 13) / 3
    base = np.stack([np.ones_like(x), x, x * x], 1)

    def residual(p):
        a = (vr - base @ p[:3] - p[6] * pattern_r) / 12
        b = (vphi - base @ p[3:6] - p[6] * pattern_phi) / 12
        return a if use == "radial" else b if use == "rotation" else np.r_[a, b]

    return least_squares(residual, [0, 0, 0, 225, 0, 0, 0.0], loss="soft_l1").x[6]


def orbit_injection(radius, age, share):
    """Exact-orbit velocity shifts today for stars born from gas with ``share`` of the excess."""
    births, times = np.linspace(4, 24, 400), np.arange(0, 1201, 5.0)
    r, vr, vphi = orbit_from_birth(births, 225 + share * claimed_excess(births), times)
    row = np.clip(np.rint(age / 5).astype(int), 0, len(times) - 1)
    out = np.empty((2, len(radius)))
    for i, (k, target) in enumerate(zip(row, radius)):
        order = np.argsort(r[k])
        out[:, i] = np.interp(target, r[k][order], vr[k][order]), np.interp(target, r[k][order], vphi[k][order]) - 225
    return out


def main() -> int:
    s = pd.read_csv(DATA)
    s["overtone"] = s.pf.isna()
    s["logp"] = np.where(s.overtone, np.log10(s.p1_o / (0.716 - 0.027 * np.log10(s.p1_o))), np.log10(s.pf))
    colour = s.j_m - s.ks_m
    d_k, cal_k = calibrate(s, s.ks_m, colour)
    d_w, cal_w = calibrate(s, s.w1mpro, colour)
    d0 = np.where(np.isfinite(d_w), (d_k + d_w) / 2, d_k)
    good = (s.b.abs() < 8) & (s.ruwe < 1.4) & (s.radial_velocity_error < 10) & (s.rv_nb_transits >= 8)
    good &= ~(np.abs(d_k / d_w - 1) > 0.35)

    def run(label, d=d0, low=10.0, high=19.0, boot=60, inject=0.0, age_scale=1.0, use="both", sun=SUN_MOTION, **pattern):
        vr, vphi, radius, azimuth = (np.asarray(q) for q in velocities(s, d, sun))
        age = ages(s, radius)
        keep = (good & (abs(positions(s, d)[3]) < 2) & (abs(vr) < 70) & (abs(vphi - 230) < 70)
                & (radius >= low) & (radius < high)).to_numpy()
        vr, vphi, radius, azimuth, age = (q[keep] for q in (vr, vphi, radius, azimuth, age))
        if inject:
            true_age = age * np.exp(0.3 * RNG.normal(size=len(age)))
            shift = orbit_injection(radius, true_age, inject)
            vr, vphi = vr + shift[0], vphi + shift[1]
        pr, pp = kick_pattern(radius, age * age_scale, claimed_excess(radius), **pattern)
        block = (azimuth // np.radians(8)).astype(int) * 100 + (radius // 1.5).astype(int)
        groups = [np.where(block == u)[0] for u in np.unique(block)]
        draws = []
        for _ in range(boot):
            j = np.concatenate([groups[k] for k in RNG.integers(0, len(groups), len(groups))])
            draws.append(fit_share(vr[j], vphi[j], radius[j], pr[j], pp[j], use))
        return dict(case=label, stars=len(vr), share=fit_share(vr, vphi, radius, pr, pp, use), error=np.std(draws))

    rows = [run("baseline", boot=300), run("radial motion only", use="radial"), run("rotation only", use="rotation")]
    rows += [run(f"ages x {a}", age_scale=a) for a in (0.5, 0.7, 0.85, 1.2, 1.4, 1.7, 2.0)]
    rows += [run(f"age scatter {a}", age_scatter=a) for a in (0.1, 0.5)]
    rows += [run("falling curve (slope -0.3)", slope=-0.3)]
    rows += [run(f"distances x {a}", d=d0 * a) for a in (0.93, 1.07)]
    rows += [run("parallax zero point 0.02 mas", d=calibrate(s, s.ks_m, colour, 0.02)[0])]
    rows += [run("2MASS only", d=d_k), run("WISE only", d=d_w), run("10-13 kpc", high=13.0), run("13-19 kpc", low=13.0)]
    rows += [run("Sun 10 km/s slower", sun=(11.1, 238.5, 7.25))]
    rows += [run(f"injected {a:.2f} (exact orbits)", inject=a) for a in (0.25, 0.5, 1.0)]
    table = pd.DataFrame(rows)

    r = np.linspace(5.3, 19, 400)
    old = np.interp(r, [5, 9.5, 15, 26.5], [235, 229, 221, 180])
    density = 0.9 * np.exp(-(r - 8.5) / 3.15)
    field = {f: np.interp(15, r, required_azimuthal_field(r, old, f * claimed_excess(r), density)) for f in (1.0, 0.13)}

    OUTPUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUTPUT / "gas_vs_stars_summary.csv", index=False, float_format="%.4f")
    pd.DataFrame([dict(band="2MASS", **cal_k), dict(band="WISE W1", **cal_w)]).to_csv(
        OUTPUT / "distance_calibration.csv", index=False, float_format="%.4f")
    print(table.to_string(index=False, float_format="%.3f"))
    print("calibration", cal_k, cal_w, sep="\n")
    print("ordered field needed at 15 kpc (µG):", {k: round(float(v), 1) for k, v in field.items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
