"""Line-of-sight rotation formula (Test 5)."""

import numpy as np

from src.gas_method import R0, THETA0, line_of_sight_curve


def _flat_curve_speed(l, distance):
    radius = np.sqrt(R0**2 + distance**2 - 2 * R0 * distance * np.cos(l))
    return (THETA0 * R0 / radius - THETA0) * np.sin(l), radius


def test_exact_distances_recover_the_curve():
    l, d = np.radians([60.0, 120.0, 230.0]), np.array([3.0, 6.0, 8.0])
    v_lsr, radius = _flat_curve_speed(l, d)
    r, v = line_of_sight_curve(l, np.zeros(3), v_lsr, d)
    assert np.allclose(r, radius) and np.allclose(v, THETA0)


def test_overestimated_distance_raises_radius_and_speed_together():
    l, d = np.radians([120.0]), np.array([6.0])
    v_lsr, radius = _flat_curve_speed(l, d)
    r, v = line_of_sight_curve(l, np.zeros(1), v_lsr, 1.2 * d)
    assert r[0] > radius[0]
    assert np.isclose(v[0] / THETA0, r[0] / radius[0])


def test_rescaling_is_exact_only_for_the_same_solar_radius():
    from src.gas_sources import rescaled_speed

    l, d = np.radians([120.0]), np.array([6.0])
    assert np.isclose(rescaled_speed(l, d, 228.0, R0, 220.0)[1][0], 228.0)
    assert rescaled_speed(l, d, 228.0, 8.5, 220.0)[1][0] > 235.0
