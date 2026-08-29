# Spherical Harmonic Field Synthesis

A progressive series of Python scripts that build up a spherical harmonic synthesis of a geomagnetic-style potential field, using Schmidt quasi-normalized associated Legendre functions — the same mathematical framework used in real geomagnetic field models such as **IGRF** (International Geomagnetic Reference Field).

## Background

Geomagnetic field models represent the field as a sum of spherical harmonics, weighted by **Gauss coefficients** (`g` and `h` terms) and built from **Schmidt quasi-normalized associated Legendre functions**, `P_n^m(cos θ)`. Each script here computes and visualizes this field on a global latitude/longitude grid, using `scipy.special.lpmv` for the underlying Legendre polynomials.

## Requirements

```bash
pip install numpy matplotlib scipy
```

## Files

### `M1_prac.py` — Degree-1 Field
The starting point: computes only the **degree-1** spherical harmonic term (`n=1`) using coefficient `g10 = -30000` (with `g11 = h11 = 0`, i.e. an axial dipole). This produces a simple latitude-banded field, analogous to a basic dipole approximation of Earth's magnetic field.

### `M2_prac.py` — Degree-1 + Degree-2 Coefficients Introduced
Extends the model by introducing **degree-2** Gauss coefficients (`g20, g21, g22, h21, h22`) alongside non-zero degree-1 off-axis terms (`g11, h11`). Both `f1` (degree-1) and `f2` (degree-2) fields are computed, but the script still plots only `f1` — degree-2 terms are calculated but not yet visualized.

### `M3_prac.py` — Degree-2 Terms Commented Out (Debug/Intermediate Step)
An intermediate/debugging version where several coefficients (`g10, g20, g21, h21`) are commented out and the degree-2 field (`f2`) is disabled. Note: this version has a duplicated `g11 * P11` term in `f1` and is kept here to document the iterative development process rather than as a corrected result.

### `M4_prac.py` — Full Degree-1 + Degree-2 Field (Final)
The complete and corrected version: computes and **combines** both degree-1 (`f1`) and degree-2 (`f2`) fields into a total field `f = f1 + f2`, and plots the combined result with a diverging colormap (`RdBu_r`) for clearer visualization of positive/negative field regions.

### 'Output:'
M1 — Degree-1 Field
The output is a simple, smooth field that varies only with latitude, not longitude — it appears as horizontal bands running east-west across the map, symmetric about the equator. This is because only the axial term (g10) is non-zero; g11 and h11 are zero, so there's no longitude dependence. It's essentially a synthetic dipole field, similar to a simplified model of Earth's main magnetic field.

M2 — Degree-1 + Degree-2 Coefficients Introduced
Although degree-2 coefficients are now defined and f2 is calculated, the plotted output (f1) is still degree-1 only — the script never actually adds f2 into what it displays. Visually, the output looks similar to M1's banding, but now with longitude variation too, since g11 and h11 are non-zero this time. The title says "Degree-2 Spherical Harmonic Field," but the image shown doesn't yet include the degree-2 contribution — worth noting if you're documenting this as a progression.

M3 — Degree-2 Terms Commented Out (Debug Step)
Several coefficients are disabled and f2 isn't computed at all. There's also a duplicated g11 * P11 term folded into f1, so the output pattern is a distorted, incorrect version of the degree-1 field — visually similar in shape to M1/M2 but with altered amplitude due to the doubled term. This one's best described as an intermediate debugging step, not a scientifically meaningful result.

M4 — Final Combined Field
This is the only script that plots the true combined field, f = f1 + f2. The output is visibly more complex than the earlier plots — instead of simple latitude bands, you get a richer pattern with more localized highs and lows across both latitude and longitude, since degree-2 terms introduce additional structure (like the cos(2φ) and sin(2φ) terms creating four-fold longitude variation). The diverging RdBu_r colormap makes the positive/negative field regions clearly distinguishable — red for one polarity, blue for the other.

## Usage

Run any script directly:

```bash
python M4_prac.py
```

Each script generates a `pcolormesh` plot of the synthetic field over longitude (x-axis) and latitude (y-axis), with a colorbar showing field magnitude.

## Notes
This repository documents an iterative learning process — from a simple degree-1 dipole field through to a full multi-degree spherical harmonic synthesis. Earlier scripts (`M1`–`M3`) are kept as-is to show progression; `M4` contains the final, corrected implementation.
