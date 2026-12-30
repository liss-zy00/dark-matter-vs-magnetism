"""
Photon-mass test: could a tiny photon mass let the tangled galactic field close the gap?

With a photon mass ``m`` Maxwell's equations become the Maxwell-Proca equations, with the reduced
Compton length ``λ = ħ/(m c)``. Ryutov, Budker & Flambaum 2019 (ApJ 871, 218; arXiv:1708.09514,
eqs. 16-17 and C13) average the Proca stress over a field tangled on a correlation length ``l``
and find an isotropic pressure

    P = (U/3) (1 - ξ²),   U = B²/2μ₀,   ξ = l/λ .

For ``ξ > 1`` the pressure is negative: gas is pulled toward the stronger field, i.e. inward and
toward the mid-plane. The inward support is therefore ``(1 - ξ²)`` times that of a massless
tangled field, ``r² (1/3) dU/dr``, which the required-field test already uses.

Only the ratio ``ξ`` enters. The photon mass is a constant of nature but ``l`` is not, so a mass
follows only once ``l`` is assumed: ``m = ħ ξ / (c l)``.

The gas-support argument below goes back to Yamaguchi 1959, Chibisov 1976 and Adelberger, Dvali &
Gruzinov (hep-ph/0306245, eqs. 14-15); here it is written as a share of the gap.

The vertical check needs neither ``B``, ``l`` nor ``m``. An isotropic negative pressure that
supplies a share ``f`` of the gap, ``dP/dr = f ρ g`` with ``U ∝ exp(-2r/l_B)``, has
``|P| = f ρ g l_B / 2``. The same pressure squeezes the gas layer, and the gas can resist at most
``ρ σ²``. With a field scale height ``H_B``, the drop of ``|P|`` between the mid-plane and ``h`` is
``|P| (1 - exp(-2h/H_B))``, so

    f ≤ 2 σ² / [ g l_B (1 - exp(-2h/H_B)) ] .

Self-gravity of the layer is ignored (it would lower the limit). The limit holds for isotropic
tangling; ``|P_n|/|P_d|`` below ``f_max`` (field tangled mostly out of the plane of the stress)
would evade it.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar

from src.config.thresholds import UNIVERSAL_CONSTANTS

__all__ = [
    "compton_length_to_mass_ev",
    "intrinsic_scatter",
    "proca_support_increments",
    "required_length_ratio",
    "slab_needed_increments",
    "vertical_share_limit",
]


def slab_needed_increments(
    radius_m: np.ndarray, enclosed_gas_mass_kg: np.ndarray, gap_m_s2: np.ndarray, half_thickness_m: np.ndarray | float
) -> np.ndarray:
    """
    ``ΔI = ∫ r² ρ_gas g dr`` between consecutive radii for gas in a slab, along the last axis.

    Same quantity as ``np.diff(required_support_integral(..., density_model="slab"))``, but it
    broadcasts over leading axes so all Monte-Carlo draws are done at once.
    """
    r, m, g = (np.asarray(x, dtype=float) for x in (radius_m, enclosed_gas_mass_kg, gap_m_s2))
    g_mid = 0.5 * (g[..., 1:] + g[..., :-1])
    r_mid = 0.5 * (r[..., 1:] + r[..., :-1])
    return g_mid * r_mid * np.diff(m, axis=-1) / (4.0 * np.pi * np.asarray(half_thickness_m, dtype=float))


def proca_support_increments(massless_support: np.ndarray, length_ratio: np.ndarray | float) -> np.ndarray:
    """Inward support of the tangled field for a photon with ``ξ = l/λ`` (ξ = 0: massless)."""
    return np.asarray(massless_support, dtype=float) * (1.0 - np.asarray(length_ratio, dtype=float) ** 2)


def required_length_ratio(needed: np.ndarray, massless_support: np.ndarray) -> np.ndarray:
    """
    ``ξ = l/λ`` whose total support equals the total need (sums along the last axis).

    NaN where the need is not positive or the field does not weaken outward (no Proca pull).
    """
    need = np.sum(needed, axis=-1)
    outward = -np.sum(massless_support, axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((need > 0) & (outward > 0), np.sqrt(1.0 + need / outward), np.nan)


def vertical_share_limit(
    gap_m_s2: float,
    field_scale_length_m: float,
    velocity_dispersion_m_s: float,
    half_thickness_m: float,
    field_scale_height_m: float,
) -> float:
    """Largest share of the gap an isotropic Proca pressure can supply without collapsing the layer."""
    drop = -np.expm1(-2.0 * half_thickness_m / field_scale_height_m)
    if not gap_m_s2 > 0:
        return float("nan")
    return float(2.0 * velocity_dispersion_m_s**2 / (gap_m_s2 * field_scale_length_m * drop))


def compton_length_to_mass_ev(compton_length_m: np.ndarray | float) -> np.ndarray:
    """``m c² = ħ c / λ`` in eV."""
    return UNIVERSAL_CONSTANTS.HBAR_C_EV_M / np.asarray(compton_length_m, dtype=float)


def intrinsic_scatter(values: np.ndarray, errors: np.ndarray) -> tuple[float, float]:
    """
    Maximum-likelihood mean and intrinsic Gaussian scatter of ``values`` with known ``errors``.

    Zero scatter means one common value fits every galaxy within its errors.
    """
    x, s = np.asarray(values, dtype=float), np.asarray(errors, dtype=float)

    def mean(tau: float) -> float:
        w = 1.0 / (s**2 + tau**2)
        return float(np.sum(w * x) / np.sum(w))

    def cost(tau: float) -> float:
        var = s**2 + tau**2
        return float(np.sum((x - mean(tau)) ** 2 / var + np.log(var)))

    upper = float(np.ptp(x))
    if not upper > 0:
        return mean(0.0), 0.0
    tau = float(minimize_scalar(cost, bounds=(0.0, upper), method="bounded").x)
    if cost(0.0) <= cost(tau):
        tau = 0.0
    return mean(tau), tau
