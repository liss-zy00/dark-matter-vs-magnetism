"""
Photon-mass test over every SPARC galaxy (see :mod:`src.physics.photon_mass`).

For each galaxy, in the outer disk:

1. ``ξ = l/λ`` needed for the Proca pull of the tangled field to close the gap, with a Monte-Carlo
   band (field strength and scale length, distance, inclination, mass-to-light, gas thickness);
2. whether one common ξ fits the sample, and how it varies with galaxy size;
3. the largest share of the gap the pull can supply before it flattens the gas layer. This limit
   does not depend on the photon mass, the correlation length or the field strength.

The field is the one used by the required-field test: each galaxy's own radio profile where it
exists, otherwise the typical measured field. Nothing is tuned to improve the agreement.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy import units as u
from scipy.stats import chi2, spearmanr

from src.config.thresholds import ASTROPHYSICAL_DEFAULTS, PHOTON_MASS, REQUIRED_FIELD
from src.physics.photon_mass import (
    compton_length_to_mass_ev,
    intrinsic_scatter,
    proca_support_increments,
    required_length_ratio,
    slab_needed_increments,
    vertical_share_limit,
)
from src.physics.required_field import (
    capped_fraction_from_increments,
    enclosed_gas_mass_kg,
    microgauss_to_energy_density,
)
from src.pipeline.constants import (
    PHOTON_MASS_REPORT_FILENAME,
    PHOTON_MASS_SUMMARY_FILENAME,
    RADIO_FIELD_PROFILES_CSV,
    REGULAR_FIELD_RATIOS_CSV,
    RESULTS_DIRNAME,
    RESULTS_PHOTON_MASS_DIRNAME,
    SPARC_CATALOG_JSON,
    SPARC_DIR,
)
from src.pipeline.required_field_runner import add_typical_field_fraction, evaluate_galaxy, load_regular_ratios
from src.providers.radio_bfield import RadioMagneticFieldProvider
from src.providers.sparc import SparcMorphologyProvider, SparcProvider

FAIL_NO_REQUIRED_RATIO = "fail_no_positive_net_gap"
WARN_TYPICAL_FIELD = "warn_typical_field"

_KPC_IN_M = float((1.0 * u.kpc).to_value(u.m))
_PC_IN_M = float((1.0 * u.pc).to_value(u.m))
_QUANTILES = (0.16, 0.50, 0.84)


def _increments(
    df: pd.DataFrame,
    start: int,
    field_ug: np.ndarray | float,
    length_kpc: np.ndarray | float,
    reference_kpc: float,
    regular_ratio: float,
    *,
    distance: np.ndarray | float = 1.0,
    velocity: np.ndarray | float = 1.0,
    light: np.ndarray | float = 1.0,
    thickness: np.ndarray | float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Needed and massless-field support per interval; the keyword factors scale the inputs (1 = nominal).

    With distance, ``r ∝ D`` and the baryonic velocities scale as ``√D``; ``velocity`` is
    ``sin i / sin i'``. Factors shaped ``(draws, 1)`` give one row per draw.
    """
    col = {k: df[k].to_numpy(dtype=float)[start:] for k in
           ("radius_kpc", "observed_velocity_kms", "gas_velocity_kms", "disk_velocity_kms", "bulge_velocity_kms")}
    r_m = col["radius_kpc"] * _KPC_IN_M * distance
    gas = col["gas_velocity_kms"]
    stars = (ASTROPHYSICAL_DEFAULTS.STELLAR_MASS_TO_LIGHT_3P6UM * col["disk_velocity_kms"] ** 2
             + ASTROPHYSICAL_DEFAULTS.STELLAR_MASS_TO_LIGHT_BULGE_3P6UM * col["bulge_velocity_kms"] ** 2)
    v2_bar = (gas * np.abs(gas) + light * stars) * distance
    gap = ((col["observed_velocity_kms"] * velocity) ** 2 - v2_bar) * 1.0e6 / r_m
    full_r = df["radius_kpc"].to_numpy(dtype=float) * _KPC_IN_M
    mass = enclosed_gas_mass_kg(full_r, df["gas_velocity_kms"].to_numpy(dtype=float))[start:] * np.square(distance)
    h_m = REQUIRED_FIELD.GAS_HALF_THICKNESS_KPC * _KPC_IN_M * thickness
    needed = slab_needed_increments(r_m, mass, gap, h_m)

    b_total = field_ug * np.exp(-(col["radius_kpc"] - reference_kpc) * distance / length_kpc)
    u_tangled = (1.0 - regular_ratio**2) * microgauss_to_energy_density(b_total)
    r_mid = 0.5 * (r_m[..., 1:] + r_m[..., :-1])
    # dU along the last axis; same expression as isotropic_pressure_support_increments, broadcast.
    massless = r_mid**2 * np.diff(u_tangled, axis=-1) / 3.0
    return needed, massless


def evaluate_photon_mass(
    df: pd.DataFrame,
    *,
    field_ug: float,
    length_kpc: float,
    reference_kpc: float,
    start: int,
    regular_ratio: float,
    length_error_dex: float,
    distance_error: float,
    inclination_deg: float,
    inclination_error_deg: float,
    rng: np.random.Generator,
    draws: int = PHOTON_MASS.MC_DRAWS,
) -> dict[str, Any]:
    """Required ``ξ``, its band, and the vertical limit for one galaxy (pure function; no I/O)."""
    needed, massless = _increments(df, start, field_ug, length_kpc, reference_kpc, regular_ratio)
    xi = float(required_length_ratio(needed, massless))
    row: dict[str, Any] = {"length_ratio_required": xi, "_needed": needed, "_massless": massless}
    if np.isfinite(xi):
        # Best case for this galaxy alone: does a constant ξ also match the radial shape?
        row["shape_share_own_ratio"] = capped_fraction_from_increments(proca_support_increments(massless, xi), needed)

    def lognormal(dex: float) -> np.ndarray:
        return 10.0 ** rng.normal(0.0, dex, (draws, 1))

    # Truncated so that a face-on or zero-distance draw cannot dominate the band.
    distance = np.clip(rng.normal(1.0, distance_error, (draws, 1)), 0.3, None)
    inc = np.clip(rng.normal(inclination_deg, inclination_error_deg, (draws, 1)), 10.0, 90.0)
    mc = required_length_ratio(*_increments(
        df, start, field_ug * lognormal(PHOTON_MASS.FIELD_ERROR_DEX), length_kpc * lognormal(length_error_dex),
        reference_kpc, regular_ratio, distance=distance,
        velocity=np.sin(np.radians(inclination_deg)) / np.sin(np.radians(inc)),
        light=lognormal(PHOTON_MASS.MASS_TO_LIGHT_ERROR_DEX), thickness=lognormal(PHOTON_MASS.THICKNESS_ERROR_DEX),
    ))
    ok = mc[np.isfinite(mc)]
    row["mc_valid_fraction"] = ok.size / draws
    if ok.size > draws / 2:
        lo, mid, hi = np.quantile(np.log10(ok), _QUANTILES)
        row.update(length_ratio_p16=10**lo, length_ratio_p84=10**hi, length_ratio_error_dex=(hi - lo) / 2)

    r_m = df["radius_kpc"].to_numpy(dtype=float)[start:] * _KPC_IN_M
    v2 = df["observed_velocity_kms"].to_numpy(dtype=float) ** 2 - df["baryonic_velocity_kms"].to_numpy(dtype=float) ** 2
    # Second scale: the paper's |dP/dr| ~ |P|/r, i.e. l_B = 2r. It is shorter in small galaxies,
    # where the typical measured length is longer than the disk and makes the limit too strict.
    for key, scale_m in (("vertical_share_limit", length_kpc * _KPC_IN_M),
                         ("vertical_share_limit_size_scale", 2.0 * float(np.median(r_m)))):
        row[key] = vertical_share_limit(
            float(np.median(v2[start:] * 1.0e6 / r_m)),
            scale_m,
            REQUIRED_FIELD.TURBULENT_DISPERSION_KMS * 1.0e3,
            REQUIRED_FIELD.GAS_HALF_THICKNESS_KPC * _KPC_IN_M,
            PHOTON_MASS.FIELD_SCALE_HEIGHT_KPC * _KPC_IN_M,
        )
    return row


_VERTICAL_LABELS = {
    "vertical_share_limit": "scale length used for ξ",
    "vertical_share_limit_size_scale": "scale set by radius (the paper's estimate)",
}


def _vertical_stats(rows: list[dict[str, Any]], key: str) -> dict[str, float]:
    values = np.array([r[key] for r in rows], dtype=float)
    values = values[np.isfinite(values)]
    lo, mid, hi = np.quantile(values, _QUANTILES)
    return {"n": values.size, "p16": lo, "median": mid, "p84": hi,
            "above_half": float(np.mean(values > 0.5)), "above_one": float(np.mean(values >= 1.0))}


def summarise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Population statistics: is one ξ enough, and does the need depend on the galaxy?"""
    ok = [r for r in rows if np.isfinite(r.get("length_ratio_error_dex", np.nan)) and np.isfinite(r["length_ratio_required"])]
    x = np.log10([r["length_ratio_required"] for r in ok])
    s = np.array([r["length_ratio_error_dex"] for r in ok])
    mean, tau = intrinsic_scatter(x, s)
    weights = 1.0 / s**2
    chi_sq = float(np.sum(weights * (x - np.sum(weights * x) / np.sum(weights)) ** 2))
    common = 10.0 ** float(np.median(x))
    supplied = np.array([
        np.sum(proca_support_increments(r["_massless"], common)) / np.sum(r["_needed"]) for r in ok
    ])
    k = PHOTON_MASS.AGREEMENT_FACTOR
    size = np.array([r["r_last_kpc"] for r in ok])
    edges = np.quantile(size, (1 / 3, 2 / 3))
    group = np.searchsorted(edges, size)
    return {
        "n": len(ok), "median": common, "p16": 10 ** np.quantile(x, 0.16), "p84": 10 ** np.quantile(x, 0.84),
        "p025": 10 ** np.quantile(x, 0.025), "p975": 10 ** np.quantile(x, 0.975),
        "error_dex": float(np.median(s)), "scatter_dex": tau, "chi2": chi_sq, "dof": len(ok) - 1,
        "p_value": float(chi2.sf(chi_sq, len(ok) - 1)),
        "within": float(np.mean((supplied >= 1 / k) & (supplied <= k))),
        "too_little": float(np.mean(supplied < 1 / k)), "too_much": float(np.mean(supplied > k)),
        "groups": [(float(np.median(size[group == g])), 10 ** float(np.median(x[group == g])), int(np.sum(group == g)))
                   for g in range(3)],
        "correlations": {
            key: tuple(map(float, spearmanr([r[key] for r in ok], x)))
            for key in ("r_last_kpc", "v_last_kms", "gas_fraction_of_v_bar_sq_outer")
        },
        "shape": np.quantile([r["shape_share_own_ratio"] for r in ok], _QUANTILES),
        "vertical": {key: _vertical_stats(ok, key) for key in _VERTICAL_LABELS},
    }


def _num(value: Any, spec: str = ".3g") -> str:
    return format(float(value), spec) if value is not None and np.isfinite(float(value)) else "—"


def build_report(
    rows: list[dict[str, Any]], stats: dict[str, Any], b_typ: float, l_typ: float, length_from_size: bool = False
) -> str:
    """Markdown report: summary first, then every galaxy."""
    slo, smid, shi = stats["shape"]
    lines = [
        "# Photon-mass test: could a tiny photon mass let magnetic fields close the gap?", "",
        "Regenerated by `python -m src.photon_mass`. Model: Ryutov, Budker & Flambaum 2019",
        "(ApJ 871, 218; arXiv:1708.09514). Outer disk, SPARC mass-to-light convention.", "",
        "`ξ = l/λ`: correlation length of the tangled field over the photon's reduced Compton length.",
        f"Field: own radio profile where it exists, otherwise {_num(b_typ)} µG decaying over "
        + ("twice the median outer radius (sensitivity run, `--length-from-size`)." if length_from_size
           else f"{_num(l_typ)} kpc."), "",
        "## 1. Required ξ", "",
        f"- Median **{_num(stats['median'])}** (p16–p84 {_num(stats['p16'])}–{_num(stats['p84'])}; n = {stats['n']}).",
        f"- Median error per galaxy {_num(stats['error_dex'], '.2f')} dex.", "",
        "| Correlation length l | Photon mass at the median ξ (eV) | Below the secure limit "
        f"({PHOTON_MASS.SECURE_MASS_LIMIT_EV:.0e} eV)? |", "|---:|---:|---|",
    ]
    for l_pc in PHOTON_MASS.CORRELATION_LENGTHS_PC:
        m = float(compton_length_to_mass_ev(l_pc * _PC_IN_M / stats["median"]))
        lines.append(f"| {l_pc:g} pc | {m:.1e} | {'yes' if m < PHOTON_MASS.SECURE_MASS_LIMIT_EV else 'no'} |")
    lines += [
        "", "## 2. Does one value fit every galaxy?", "",
        f"- χ² = {_num(stats['chi2'], '.0f')} for {stats['dof']} degrees of freedom (p = {stats['p_value']:.1e}).",
        f"- Intrinsic scatter beyond the errors: **{_num(stats['scatter_dex'], '.2f')} dex**.",
        f"- With the median ξ in every galaxy, the pull matches the gap within a factor "
        f"{PHOTON_MASS.AGREEMENT_FACTOR:g} in **{stats['within']:.0%}**; too weak in {stats['too_little']:.0%}, "
        f"too strong in {stats['too_much']:.0%}.",
        f"- Because λ is universal, the 95 % range of ξ ({_num(stats['p025'])}–{_num(stats['p975'])}) would have to come "
        f"from l varying by a factor {_num(stats['p975'] / stats['p025'], '.1f')} between galaxies.",
        f"- Radial shape, each galaxy with its own best ξ: median share {smid:.0%} (p16–p84 {slo:.0%}–{shi:.0%}).", "",
        "| Galaxies by size | Median last radius (kpc) | Median ξ | n |", "|---|---:|---:|---:|",
    ]
    for label, (radius, xi, n) in zip(("small", "medium", "large"), stats["groups"]):
        lines.append(f"| {label} | {_num(radius)} | {_num(xi)} | {n} |")
    lines += ["", "| ξ against | Spearman ρ | p |", "|---|---:|---:|"]
    names = {"r_last_kpc": "last radius", "v_last_kms": "last rotation speed",
             "gas_fraction_of_v_bar_sq_outer": "gas fraction (outer)"}
    lines += [f"| {names[k]} | {rho:+.2f} | {p:.1e} |" for k, (rho, p) in stats["correlations"].items()]
    lines += [
        "", "## 3. Vertical limit (independent of the photon mass)", "",
        "The same pull squeezes the gas toward the mid-plane. Largest share of the gap before it exceeds the",
        f"turbulent support ρσ² (σ = {REQUIRED_FIELD.TURBULENT_DISPERSION_KMS:g} km/s, field scale height "
        f"{PHOTON_MASS.FIELD_SCALE_HEIGHT_KPC:g} kpc):", "",
        "| Field scale length | Median share | p16–p84 | Galaxies above 50 % | Galaxies at 100 % | n |",
        "|---|---:|---:|---:|---:|---:|",
        *(f"| {label} | **{v['median']:.1%}** | {v['p16']:.1%}–{v['p84']:.1%} | {v['above_half']:.0%} | "
          f"{v['above_one']:.0%} | {v['n']} |"
          for label, v in ((_VERTICAL_LABELS[k], v) for k, v in stats["vertical"].items())), "",
        "It assumes isotropic tangling, as the model does. A field whose vertical stress is smaller than its",
        "in-plane stress by about this factor would evade it. The limit scales as σ²: counting equal cosmic-ray",
        "and thermal support on top of turbulence raises it about threefold.", "",
        "## Limits of this test", "",
        "- The required mass is above the galactic bound of ~1e-27 to 1e-26 eV (Yamaguchi 1959; Chibisov 1976;",
        "  Adelberger, Dvali & Gruzinov, hep-ph/0306245), which rests on a similar gas-support argument and",
        "  is not regarded as established (Goldhaber & Nieto, arXiv:0809.1003).",
        "- l has not been measured in these galaxies, so section 2 alone cannot exclude a photon mass.",
        "- Most galaxies use the typical field, not their own: part of the scatter in ξ is unmodelled field",
        "  variation. The Monte-Carlo band includes 0.15 dex for it.",
        "- The pull acts on gas, not on long-lived stars (Ryutov et al., section 6).",
        "", "## Every galaxy", "",
        "| galaxy | ξ (p16–p84) | shape share | vertical limit | flags |", "|---|---:|---:|---:|---|",
    ]
    for r in sorted(rows, key=lambda q: q["galaxy_name"]):
        lines.append(
            f"| {r['galaxy_name']} | {_num(r.get('length_ratio_required'))} ({_num(r.get('length_ratio_p16'))}–"
            f"{_num(r.get('length_ratio_p84'))}) | {_num(r.get('shape_share_own_ratio'), '.0%')} | "
            f"{_num(r.get('vertical_share_limit'), '.1%')} | {', '.join(r['audit_flags']) or '—'} |"
        )
    return "\n".join([*lines, ""])


def run_photon_mass(
    *,
    project_root: Path,
    output_dir: Path | None = None,
    draws: int = PHOTON_MASS.MC_DRAWS,
    length_from_size: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """
    Evaluate every SPARC rotation curve; write the summary CSV and the report.

    ``length_from_size`` gives galaxies without their own radio profile a field scale length of
    twice their median outer radius instead of the typical measured length (sensitivity run).
    """
    by_galaxy: dict[str, list[Any]] = {}
    for p in RadioMagneticFieldProvider(project_root / RADIO_FIELD_PROFILES_CSV).load_profiles():
        by_galaxy.setdefault(p.galaxy, []).append(p)
    ratios, ratio_median, _note = load_regular_ratios(project_root / REGULAR_FIELD_RATIOS_CSV)
    sparc = SparcProvider()
    morphology = SparcMorphologyProvider(project_root / SPARC_CATALOG_JSON)
    catalogue = morphology.load_morphology_lookup()

    base, frames = [], {}
    for path in sorted((project_root / SPARC_DIR).glob("*_rotmod.dat")):
        name = path.name.replace("_rotmod.dat", "")
        df, distance = sparc.load_rotation_curve(path)
        df = df[df["radius_kpc"] > 0].sort_values("radius_kpc").reset_index(drop=True)
        frames[name] = df
        key = name.upper()
        base.append(evaluate_galaxy(name, df, distance, by_galaxy.get(key, []), ratios.get(key, ratio_median)))
    lengths = [r["radio_scale_length_kpc"] for r in base if np.isfinite(r.get("radio_scale_length_kpc", np.nan))]
    length_error = float(np.std(np.log10(lengths), ddof=1))
    b_typ, l_typ = add_typical_field_fraction(base)

    rng = np.random.default_rng(PHOTON_MASS.MC_SEED)
    rows = []
    for b in base:
        name, df = b["galaxy_name"], frames[b["galaxy_name"]]
        row: dict[str, Any] = {"galaxy_name": name, "audit_flags": list(b["audit_flags"])}
        rows.append(row)
        if row["audit_flags"]:
            continue
        own = np.isfinite(b["radio_edge_field_ug"]) and np.isfinite(b["radio_scale_length_kpc"])
        if not own:
            row["audit_flags"].append(WARN_TYPICAL_FIELD)
        outer = int(np.searchsorted(df["radius_kpc"], REQUIRED_FIELD.OUTER_DISK_START_FRACTION * b["r_last_kpc"]))
        size_length = 2.0 * float(np.median(df["radius_kpc"].iloc[outer:]))
        cat = catalogue[morphology.normalize_galaxy_name(name)]
        row.update({k: b[k] for k in ("r_last_kpc", "gas_fraction_of_v_bar_sq_outer")})
        row["v_last_kms"] = float(df["observed_velocity_kms"].iloc[-1])
        row.update(evaluate_photon_mass(
            df, start=outer,
            field_ug=b["radio_edge_field_ug"] if own else b_typ,
            length_kpc=b["radio_scale_length_kpc"] if own else (size_length if length_from_size else l_typ),
            reference_kpc=b["radio_edge_radius_kpc"] if own else b["outer_disk_start_kpc"],
            regular_ratio=b["regular_to_total_ratio"], length_error_dex=length_error,
            distance_error=float(cat["distance_uncertainty_mpc"]) / b["sparc_distance_mpc"],
            inclination_deg=float(cat["inclination_deg"]),
            inclination_error_deg=float(cat["inclination_uncertainty_deg"]), rng=rng, draws=draws,
        ))
        if not np.isfinite(row["length_ratio_required"]):
            row["audit_flags"].append(FAIL_NO_REQUIRED_RATIO)
    stats = summarise(rows)

    out = output_dir or project_root / RESULTS_DIRNAME / RESULTS_PHOTON_MASS_DIRNAME
    out.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")} for r in rows])
    table["audit_flags"] = table["audit_flags"].apply(";".join)
    table.to_csv(out / PHOTON_MASS_SUMMARY_FILENAME, index=False)
    (out / PHOTON_MASS_REPORT_FILENAME).write_text(build_report(rows, stats, b_typ, l_typ, length_from_size), encoding="utf-8")
    return rows, stats


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Photon-mass test: Maxwell-Proca pull of the tangled field.")
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--length-from-size", action="store_true",
                        help="Field scale length = 2 x median outer radius where not measured (sensitivity).")
    args = parser.parse_args(argv)
    _rows, stats = run_photon_mass(project_root=args.project_root.resolve(), output_dir=args.output_dir,
                                   length_from_size=args.length_from_size)
    print(f"Photon-mass test: {stats['n']} galaxies, median l/lambda = {stats['median']:.3g}, "
          f"vertical limit {stats['vertical']['vertical_share_limit']['median']:.1%} of the gap.")
    return 0
