"""
Birth-kick test: do young stars remember gas that rotates faster than gravity alone allows?

Gas that is helped by a non-gravitational inward force (magnetic tension, for example) can rotate
at ``v_c + δ``. A star formed from it keeps the velocity but not the force, so it is born too fast
for its orbit and moves outward. The mechanism is that of Battaner, Florido & Jimenez-Vicente 2002
(astro-ph/0204073), who used it to explain where stellar discs end. Here it is turned into a
prediction as a function of stellar age.

To first order in ``δ/v_c`` (epicycle approximation, circular speed ``∝ R^β``) stars of age ``t``
now at radius ``R`` have, relative to a circular orbit,

    ΔV_R = sqrt(2/(1+β)) δ sin(κt),    ΔV_φ = δ cos(κt),    κ = sqrt(2(1+β)) v_c/R .

``ΔV_φ`` does not need ``v_c``: only the change with age is used.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]

KMS_KPC_TO_PER_MYR = 1.0 / 977.792
MU0 = 4.0e-7 * np.pi
KPC_M = 3.0856775814913673e19
PROTON_KG = 1.67262192e-27


def claimed_excess(radius_kpc: Array) -> Array:
    """Gas minus old-star rotation speed (km/s): Nelson, Sofue & Williams 2026, §3.2 (5.2-21.7 kpc)."""
    return 2.54 * np.asarray(radius_kpc, dtype=float) - 13.27


def epicyclic_frequency(radius_kpc: Array, circular_speed: float, slope: float = 0.0) -> Array:
    """κ in rad/Myr for a circular speed ``∝ R^slope`` equal to ``circular_speed`` (km/s) at R."""
    return np.sqrt(2.0 * (1.0 + slope)) * circular_speed / np.asarray(radius_kpc) * KMS_KPC_TO_PER_MYR


def kick_pattern(
    radius_kpc: Array,
    age_myr: Array,
    excess: Array,
    circular_speed: float = 225.0,
    slope: float = 0.0,
    age_scatter: float = 0.3,
) -> tuple[Array, Array]:
    """Mean ``(ΔV_R, ΔV_φ)`` in km/s, averaged over a lognormal age error of width ``age_scatter``."""
    nodes, weights = np.polynomial.hermite_e.hermegauss(21)
    weights = weights / weights.sum()
    phase = (epicyclic_frequency(radius_kpc, circular_speed, slope) * age_myr)[:, None]
    phase = phase * np.exp(age_scatter * nodes)
    radial = np.sqrt(2.0 / (1.0 + slope)) * excess * (np.sin(phase) @ weights)
    azimuthal = excess * (np.cos(phase) @ weights)
    return radial, azimuthal


def orbit_from_birth(
    birth_radius: Array, birth_speed: Array, times_myr: Array, circular_speed: float = 225.0
) -> tuple[Array, Array, Array]:
    """Exact planar orbits in a flat-rotation potential: ``R``, ``V_R``, ``V_φ`` at each time (rows)."""
    momentum = birth_radius * birth_speed
    radius, radial = birth_radius.astype(float).copy(), np.zeros_like(birth_radius, dtype=float)
    out = [(radius.copy(), radial.copy())]

    def accel(r: Array) -> Array:
        return momentum**2 / r**3 - circular_speed**2 / r

    for start, stop in zip(times_myr[:-1], times_myr[1:]):
        steps = max(1, int(np.ceil((stop - start) / 0.5)))
        dt = (stop - start) / steps * KMS_KPC_TO_PER_MYR
        for _ in range(steps):
            radial = radial + 0.5 * dt * accel(radius)
            radius = radius + dt * radial
            radial = radial + 0.5 * dt * accel(radius)
        out.append((radius.copy(), radial.copy()))
    all_r = np.array([o[0] for o in out])
    return all_r, np.array([o[1] for o in out]), momentum / all_r


def required_azimuthal_field(
    radius_kpc: Array, old_star_speed: Array, excess: Array, density_cm3: Array
) -> Array:
    """
    Weakest ordered azimuthal field (µG) that supports gas rotating ``excess`` faster.

    Solves ``d(r²U)/dr = r ρ [(v+δ)² − v²]`` with no field at the inner edge, as in the
    required-field test, for hydrogen density ``density_cm3`` (helium added).
    """
    r = np.asarray(radius_kpc) * KPC_M
    rho = 1.36 * PROTON_KG * density_cm3 * 1e6
    term = r * rho * ((old_star_speed + excess) ** 2 - old_star_speed**2) * 1e6
    integral = np.concatenate([[0.0], np.cumsum(0.5 * (term[1:] + term[:-1]) * np.diff(r))])
    return np.sqrt(2.0 * MU0 * np.maximum(integral, 0.0)) / r * 1e10
