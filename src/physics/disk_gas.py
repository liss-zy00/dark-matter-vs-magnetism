"""
Gas surface density of a disk from SPARC's gas rotation curve.

``M(<r) = V² r / G`` holds for a sphere. SPARC computes ``V_gas`` for a thin disk, whose outer gas also
pulls outward, so the spherical formula gives too much gas inside, too little outside, and none at all
where ``V_gas² r`` stops growing. Here the thin-disk relation is inverted instead. A ring of mass ``m``
and radius ``a`` gives, at radius ``r`` in its plane,

    V²(r) = (G m / π) [ K(k²)/(r + a) + E(k²)/(r − a) ] ,    k² = 4 r a / (r + a)² ,

and a non-negative, piecewise-linear ``Σ(r)`` is fitted to ``V_gas |V_gas|``. The gas may continue to
1.4 times the last radius, where it still affects the curve. A smoothness term keeps the fit stable.

Check against the SPARC catalogue, not used in the fit: at the radius where HI should be 1 Msun/pc², this
gives 1.17 (0.91-1.91, p16-p84) and is within a factor 2 for 85 % of 74 galaxies; the spherical formula
gives 1.46 (0.30-2.91) and 45 %. Total mass inside the last point over 1.33 M_HI: 0.95 against 1.32.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.optimize import nnls
from scipy.special import ellipe, ellipk

from src.config.thresholds import UNIVERSAL_CONSTANTS

_EXTENSION = 1.4
_RINGS = 600
_SMOOTHING = 0.1


@lru_cache(maxsize=1)
def _unit_kernel() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ring edges, ring centres and V²/(G Σ R_max) at the edges, for a disk of unit radius."""
    edges = np.linspace(0.0, 1.0, _RINGS + 1)
    centre = 0.5 * (edges[1:] + edges[:-1])
    r, a = edges[1:, None], centre[None, :]
    k2 = 4 * r * a / (r + a) ** 2
    per_mass = (ellipk(k2) / (r + a) + ellipe(k2) / (r - a)) / np.pi
    return edges[1:], centre, per_mass * 2 * np.pi * centre * edges[1]


def _solve(radius_m: np.ndarray, gas_velocity_kms: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r = np.asarray(radius_m, dtype=float)
    v = np.nan_to_num(np.asarray(gas_velocity_kms, dtype=float)) * 1.0e3
    target = v * np.abs(v)
    size = _EXTENSION * r[-1]
    knots = np.unique(np.r_[0.0, r, np.linspace(r[-1], size, 5)[1:]])
    if not np.any(target > 0):
        return knots, np.zeros(knots.size)
    edges, centre, kernel = _unit_kernel()
    hats = np.array([np.interp(centre * size, knots, row) for row in np.eye(knots.size)]).T
    response = kernel @ hats * float(UNIVERSAL_CONSTANTS.G_SI) * size
    design = np.array([np.interp(r, edges * size, column) for column in response.T]).T
    scale = target.max()
    unit = scale / np.abs(design).sum(axis=1).mean()
    smooth = _SMOOTHING * np.diff(np.eye(knots.size), 2, axis=0)
    solution, _ = nnls(np.r_[design * unit / scale, smooth], np.r_[target / scale, np.zeros(len(smooth))])
    return knots, solution * unit


def disk_gas_surface_density(radius_m: np.ndarray, gas_velocity_kms: np.ndarray) -> np.ndarray:
    """``Σ_gas`` (kg m⁻², helium included) at the given radii, which must be sorted ascending."""
    knots, sigma = _solve(radius_m, gas_velocity_kms)
    return np.interp(np.asarray(radius_m, dtype=float), knots, sigma)


def disk_enclosed_gas_mass_kg(radius_m: np.ndarray, gas_velocity_kms: np.ndarray) -> np.ndarray:
    """``∫ 2π r Σ dr`` from the centre to each radius (kg)."""
    knots, sigma = _solve(radius_m, gas_velocity_kms)
    fine = np.unique(np.r_[np.linspace(0.0, knots[-1], 2000), knots])
    ring = 2 * np.pi * fine * np.interp(fine, knots, sigma)
    mass = np.r_[0.0, np.cumsum(0.5 * (ring[1:] + ring[:-1]) * np.diff(fine))]
    return np.interp(np.asarray(radius_m, dtype=float), fine, mass)
