"""Birth-kick test (Test 4): epicycle formula, exact orbits and required field."""

import numpy as np
import pytest

from src.physics.birth_kick import (
    claimed_excess,
    epicyclic_frequency,
    kick_pattern,
    orbit_from_birth,
    required_azimuthal_field,
)


def test_claimed_excess_matches_published_line():
    assert claimed_excess(15.0) == pytest.approx(24.83)


def test_circular_orbit_stays_circular():
    r, vr, vphi = orbit_from_birth(np.array([12.0]), np.array([225.0]), np.arange(0, 501, 10.0))
    assert np.allclose(r, 12.0) and np.allclose(vr, 0.0) and np.allclose(vphi, 225.0)


def test_newborn_stars_keep_the_gas_velocity():
    vr, vphi = kick_pattern(np.array([15.0]), np.array([0.0]), np.array([20.0]))
    assert vr[0] == pytest.approx(0.0) and vphi[0] == pytest.approx(20.0)


def test_formula_agrees_with_exact_orbit_for_a_small_kick():
    times = np.arange(0, 251, 10.0)
    r, vr, vphi = orbit_from_birth(np.array([15.0]), np.array([226.0]), times)
    pr, pp = kick_pattern(np.full(len(times), 15.0), times, np.full(len(times), 1.0), age_scatter=1e-6)
    assert np.allclose(vr[:, 0], pr, atol=0.03)
    assert np.allclose(vphi[:, 0] - 225.0, pp, atol=0.03)


def test_stars_move_outward_first():
    quarter = np.pi / 2 / epicyclic_frequency(15.0, 225.0)
    vr, _ = kick_pattern(np.array([15.0]), np.array([quarter]), np.array([10.0]), age_scatter=1e-6)
    assert vr[0] == pytest.approx(np.sqrt(2) * 10.0, rel=1e-3)


def test_required_field_is_zero_without_excess_and_grows_with_it():
    r = np.linspace(6, 18, 200)
    speed, density = np.full(200, 225.0), np.full(200, 0.1)
    fields = [required_azimuthal_field(r, speed, np.full(200, e), density)[-1] for e in (0.0, 10.0, 20.0)]
    assert fields[0] == 0.0 and 0 < fields[1] < fields[2]
