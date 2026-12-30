# Methods

How each test works, with the equations and the code that runs it.

## The question

Stars and gas in the outer parts of spiral galaxies orbit faster than the visible (baryonic) mass
can explain. At each radius *r* the **acceleration gap** is

```
gap(r) = V_obs²(r)/r − V_bar²(r)/r ,      V_bar² = V_gas² + Υ_disk V_disk² + Υ_bulge V_bulge²
```

The standard explanation is a halo of dark matter. The **E-G hypothesis** behind this project
(see [`docs/THEORY.md`](THEORY.md)) asks whether part of
the gap could instead be a magnetic (Lorentz) force acting on the interstellar gas. Galaxies do
have magnetic fields of a few microgauss, and in magnetohydrodynamics (MHD) the force per unit
volume is

```
f = (∇×B)×B/μ₀ = −∇(B²/2μ₀)  +  (B·∇)B/μ₀
              magnetic pressure   magnetic tension
```

The project is built as a **falsification test**: a "no" is reported with the same care as a "yes".

## Which part of the field can help

Only a force that points **inward** can stand in for missing gravity.

- **Pressure** `−dU/dr` (with `U = B²/2μ₀`) pushes **outward** wherever the field weakens with
  radius, which is everywhere it has been measured. It makes the gap **larger**.
- **Tension** of a field wound around the galaxy (azimuthal field) pulls **inward**:
  `f_r = −dU/dr − 2U/r = −(1/r²) d(r²U)/dr`.
- Only the **regular** (large-scale, coherent) field has net tension. The **turbulent**, tangled
  field acts as an isotropic pressure `U/3`, which again pushes outward where it weakens.
- A field `B ∝ 1/r`, the field around a current-carrying filament, has constant `r²U`. Its pressure
  and tension cancel and it exerts **no force at all**.

## Test 1 — resolved radio field (forward test)

For the 7 galaxies with a radially resolved radio field, the measured B(r) gives a magnetic
acceleration at each radius. This is compared with the gap over the outer 20 % of the overlapping
radii:

```
coverage = (−a_B,outward) / gap        (+1 = closes the gap, 0 = nothing, < 0 = makes it worse)
```

Code: [`src/physics/resolved_field.py`](../src/physics/resolved_field.py),
[`src/pipeline/resolved_field_runner.py`](../src/pipeline/resolved_field_runner.py).

## Test 2 — the weakest field that would close the gap (inverse test)

For every SPARC galaxy, the force balance for an azimuthal field gives a first-order equation:

```
d(r²U)/dr = r² ρ_gas(r) gap(r)
```

Its smallest non-negative solution is a **lower bound** on the field that would explain the whole
gap. The gas density comes from SPARC's `V_gas` (helium included), inverted as a thin disk
([`src/physics/disk_gas.py`](../src/physics/disk_gas.py)) and placed in a layer of
half-thickness h = 1 kpc. That thickness is generous: thinner gas is denser and needs a stronger
field. `V_gas` contains no molecular gas, so the density is too low where H₂ matters (inner disks, mainly
Test 1). This also favours the hypothesis: denser gas would lower the magnetic share.

Because the equation is exact between any two radii, the **share of the gap** that a given field
explains is

```
share = Σ min(Δ(r²U), ΔI) / Σ ΔI ,      I(r) = ∫ r² ρ_gas gap dr
```

Each interval is capped at what it needs, so excess support where there is little gas cannot
cover a deficit elsewhere. The share is computed three ways:

- **total field**, treated as if all of it were regular. This was the first, generous version.
- **regular field only**: `B_reg = (B_reg/B_tot) × B_tot`, the only part with tension.
- **regular + tangled**: regular tension plus the outward pressure of the turbulent rest.

Code: [`src/physics/required_field.py`](../src/physics/required_field.py),
[`src/pipeline/required_field_runner.py`](../src/pipeline/required_field_runner.py). Derivations:
[theory](THEORY.md) §3.6 and §5.9.

## Test 3 — a photon with mass

If the photon had a tiny mass, Maxwell's equations would become the Maxwell-Proca equations and the
tangled field could pull gas **inward**
([Ryutov, Budker & Flambaum 2019](https://arxiv.org/abs/1708.09514)). Its pressure becomes

```
P = (U/3)(1 − ξ²) ,      ξ = l / λ ,      λ = ħ/(m c)
```

with *l* the correlation length of the tangled field. Two questions are asked in the outer disk:

- **Which ξ closes the gap, and is it the same everywhere?** The photon mass is a constant of nature,
  so differences in ξ between galaxies must come from *l*.
- **Can the gas layer survive it?** The same pull squeezes the disk vertically. Gas turbulence can
  resist at most `ρσ²`, which limits the share of the gap whatever the photon mass is.

Code: [`src/physics/photon_mass.py`](../src/physics/photon_mass.py),
[`src/pipeline/photon_mass_runner.py`](../src/pipeline/photon_mass_runner.py). Derivation: [theory](THEORY.md) §5.10.

## Test 4 — do young stars remember faster gas?

[Nelson, Sofue & Williams 2026](https://arxiv.org/abs/2606.11872) report that Milky Way gas rotates faster
than old stars, and mention magnetic fields as a possible reason. A star born from magnetically
supported gas loses that support ([Battaner et al. 2002](https://arxiv.org/abs/astro-ph/0204073)) and must
move outward first, by an amount that depends on its age. Gaia DR4 Cepheids have both ages and velocities.

Code: [`src/physics/birth_kick.py`](../src/physics/birth_kick.py), [`src/gas_vs_stars.py`](../src/gas_vs_stars.py).

[← Back to the overview](../README.md)
