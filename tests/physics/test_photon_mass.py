"""Photon-mass test: analytic checks of the Maxwell-Proca pull."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.config.thresholds import UNIVERSAL_CONSTANTS
from src.physics.photon_mass import (
    compton_length_to_mass_ev,
    intrinsic_scatter,
    proca_support_increments,
    required_length_ratio,
    slab_needed_increments,
    vertical_share_limit,
)
from src.physics.required_field import (
    DENSITY_SLAB,
    isotropic_pressure_support_increments,
    microgauss_to_energy_density,
    required_support_integral,
)
from src.pipeline.photon_mass_runner import _increments, evaluate_photon_mass

KPC = 3.0856775814913673e19


def _curve() -> pd.DataFrame:
    r = np.linspace(5.0, 30.0, 26)
    gas, disk = np.linspace(20.0, 45.0, 26), np.full(26, 90.0)
    return pd.DataFrame({
        "radius_kpc": r, "observed_velocity_kms": np.full(26, 150.0), "gas_velocity_kms": gas,
        "disk_velocity_kms": disk, "bulge_velocity_kms": np.zeros(26),
        "baryonic_velocity_kms": np.sqrt(gas**2 + 0.5 * disk**2),
    })


def _evaluate(**errors: float) -> dict:
    kw = {"length_error_dex": 0.1, "distance_error": 0.1, "inclination_error_deg": 4.0} | errors
    return evaluate_photon_mass(
        _curve(), field_ug=8.0, length_kpc=29.0, reference_kpc=15.0, start=10, regular_ratio=0.1,
        inclination_deg=60.0, rng=np.random.default_rng(1), draws=500, **kw,
    )


def test_massless_photon_gives_the_ordinary_tangled_field_and_unit_ratio_gives_none() -> None:
    massless = np.array([-2.0, -1.0])
    assert np.allclose(proca_support_increments(massless, 0.0), massless)
    assert np.allclose(proca_support_increments(massless, 1.0), 0.0)
    assert np.all(proca_support_increments(massless, 3.0) > 0)  # pulls inward


def test_required_ratio_round_trip_and_undefined_cases() -> None:
    massless, needed = np.array([-2.0, -1.0]), np.array([30.0, 45.0])
    xi = required_length_ratio(needed, massless)
    assert np.sum(proca_support_increments(massless, xi)) == pytest.approx(np.sum(needed))
    assert np.isnan(required_length_ratio(-needed, massless))
    assert np.isnan(required_length_ratio(needed, -massless))  # field growing outward


def test_matches_the_published_formula_in_cgs() -> None:
    # Ryutov et al. eq. 22 with |dP/dr| ~ |P|/R: (l/lambda)^2 = 24 pi n m_p v^2 / B^2 (CGS), plus the
    # ordinary-pressure 1 of eq. C13. Their inputs (eq. 19: n = 0.3 cm^-3, B = 2 uG, v = 220 km/s) give
    # ~4600, i.e. l/lambda ~ 68; the paper's text quotes ~500 (~22), which its own eq. 22 does not give.
    n, m_p, v, b = 0.3, 1.67262e-24, 2.2e7, 2.0e-6
    expected = 1.0 + 24.0 * np.pi * n * m_p * v**2 / b**2
    r = 10 * KPC
    force = n * 1e6 * m_p * 1e-3 * (v * 1e-2) ** 2 / r
    u_field = float(microgauss_to_energy_density(b * 1e6))
    xi = required_length_ratio(np.array([force]), np.array([-u_field / 3.0 / r]))
    assert float(xi) ** 2 == pytest.approx(expected, rel=1e-3)


def test_slab_increments_match_the_required_field_test() -> None:
    r = np.linspace(2.0, 20.0, 15) * KPC
    m, g = np.linspace(1.0, 9.0, 15) * 1e39, np.linspace(5.0, 1.0, 15) * 1e-11
    ref = np.diff(required_support_integral(r, m, g, density_model=DENSITY_SLAB, half_thickness_m=KPC))
    assert np.allclose(slab_needed_increments(r, m, g, KPC), ref)


def test_runner_field_support_matches_the_shared_formula() -> None:
    df = _curve()
    _needed, massless = _increments(df, 0, 8.0, 29.0, 15.0, 0.0)
    r = df["radius_kpc"].to_numpy()
    u_field = microgauss_to_energy_density(8.0 * np.exp(-(r - 15.0) / 29.0))
    assert np.allclose(massless, isotropic_pressure_support_increments(r * KPC, u_field))


def test_mass_from_compton_length() -> None:
    # hbar c = 197.327 MeV fm.
    assert UNIVERSAL_CONSTANTS.HBAR_C_EV_M == pytest.approx(1.97327e-7, rel=1e-5)
    assert float(compton_length_to_mass_ev(1.97327e-7)) == pytest.approx(1.0, rel=1e-5)


def test_vertical_limit_balances_pressure_and_turbulence() -> None:
    g, l_b, sigma, h, h_b, rho = 2e-11, 29 * KPC, 1e4, KPC, 5.6 * KPC, 1e-22
    share = vertical_share_limit(g, l_b, sigma, h, h_b)
    pressure = share * rho * g * l_b / 2
    assert pressure * (1 - np.exp(-2 * h / h_b)) == pytest.approx(rho * sigma**2)
    assert np.isnan(vertical_share_limit(-g, l_b, sigma, h, h_b))


def test_zero_errors_collapse_to_nominal(monkeypatch: pytest.MonkeyPatch) -> None:
    import src.pipeline.photon_mass_runner as runner
    from dataclasses import replace

    monkeypatch.setattr(runner, "PHOTON_MASS", replace(
        runner.PHOTON_MASS, FIELD_ERROR_DEX=0.0, MASS_TO_LIGHT_ERROR_DEX=0.0, THICKNESS_ERROR_DEX=0.0))
    row = _evaluate(length_error_dex=0.0, distance_error=0.0, inclination_error_deg=0.0)
    assert row["length_ratio_p16"] == pytest.approx(row["length_ratio_required"])
    assert row["length_ratio_error_dex"] == pytest.approx(0.0, abs=1e-12)


def test_band_brackets_the_nominal_value() -> None:
    row = _evaluate()
    assert row["length_ratio_p16"] < row["length_ratio_required"] < row["length_ratio_p84"]


def test_intrinsic_scatter_recovers_zero_and_injected_values() -> None:
    rng = np.random.default_rng(3)
    s = np.full(4000, 0.1)
    assert intrinsic_scatter(rng.normal(1.0, 0.1, 4000), s)[1] < 0.03
    mean, tau = intrinsic_scatter(rng.normal(1.0, np.hypot(0.1, 0.3), 4000), s)
    assert mean == pytest.approx(1.0, abs=0.02) and tau == pytest.approx(0.3, abs=0.02)
