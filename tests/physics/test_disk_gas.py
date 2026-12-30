"""Thin-disk inversion of the gas rotation curve."""

import numpy as np
import pytest
from scipy.special import i0, i1, k0, k1

from src.config.thresholds import UNIVERSAL_CONSTANTS
from src.physics.disk_gas import disk_enclosed_gas_mass_kg, disk_gas_surface_density

KPC = 3.0856775814913673e19


def _exponential_disk(points: int = 30):
    """Freeman 1970: exact rotation curve of a thin exponential disk."""
    h, sigma0, r = 3.0 * KPC, 0.02, np.linspace(0.5, 15.0, points) * KPC
    y = r / (2 * h)
    v2 = 4 * np.pi * UNIVERSAL_CONSTANTS.G_SI * sigma0 * h * y**2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return r, np.sqrt(v2) / 1e3, sigma0 * np.exp(-r / h), h, sigma0


def test_recovers_an_exponential_disk():
    r, v, sigma, h, sigma0 = _exponential_disk()
    assert np.allclose(disk_gas_surface_density(r, v)[1:-3], sigma[1:-3], rtol=0.15)
    x = r / h
    exact = 2 * np.pi * sigma0 * h**2 * (1 - np.exp(-x) * (1 + x))
    assert np.allclose(disk_enclosed_gas_mass_kg(r, v)[2:], exact[2:], rtol=0.03)


def test_density_scales_with_velocity_squared():
    r, v, *_ = _exponential_disk()
    assert np.allclose(disk_gas_surface_density(r, 2 * v), 4 * disk_gas_surface_density(r, v), rtol=1e-6)


def test_central_hole_gives_no_negative_gas():
    r = np.linspace(1, 20, 20) * KPC
    v = np.where(r < 4 * KPC, -8.0, 30.0)
    assert np.all(disk_gas_surface_density(r, v) >= 0)


def test_no_gas_curve_means_no_gas():
    r = np.linspace(1, 20, 20) * KPC
    assert disk_enclosed_gas_mass_kg(r, np.zeros(20))[-1] == pytest.approx(0.0)
