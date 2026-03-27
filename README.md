# Subhalo--Stream Perturbations in CDM

Velocity perturbations of cold stellar streams by dark matter subhalos, following the impulse approximation framework of [Erkal & Belokurov (2015)](https://doi.org/10.1093/mnras/stv655).

## Overview

This repository contains code to compute and visualize how dark matter subhalo encounters perturb the kinematics and density of cold stellar streams (e.g., GD-1). The main questions addressed:

1. **What are the velocity kick profiles** for CDM-motivated subhalos at M = 10^5 -- 10^8 Msun?
2. **Are the kicks detectable** above the intrinsic stream dispersion (sigma ~ 1 km/s)?
3. **Do subhalo impacts heat the stream**, or just shift the velocity track?
4. **How does the perturbation evolve** over time via phase mixing?

## Key Results

- Subhalo kicks become detectable (kick/sigma > 0.4) at **M >= 10^7 Msun** for GD-1-like streams
- At t = 0, kicks are **purely coherent** -- they shift the velocity track but do not increase dispersion
- After track subtraction, residual sigma = intrinsic sigma for all subhalo masses
- Over ~500 Myr, **phase mixing** converts coherent kicks into genuine heating (~30% sigma increase in the gap region)
- Outside the gap, the stream remains unheated

## Subhalo Mass--Size Relation

We use NFW field halos with the [Dutton & Maccio (2014)](https://doi.org/10.1093/mnras/stu742) concentration--mass relation, then apply tidal stripping via [Penarrubia et al.](https://doi.org/10.1088/0004-637X/673/1/226) tidal tracks with f_b = 0.03 (97% mass loss):

| M_bound [Msun] | r_s [pc] | Peak kick [km/s] | kick / sigma |
|-----------------|----------|-------------------|--------------|
| 10^5            | 29       | 0.032             | 0.03         |
| 10^6            | 80       | 0.116             | 0.12         |
| 10^7            | 218      | 0.428             | 0.43         |
| 10^8            | 592      | 1.574             | 1.57         |

## Fiducial Parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| r_0       | 20 kpc | Stream orbital radius |
| v_y       | 190 km/s | Stream orbital velocity |
| w_perp    | 100 km/s | Perpendicular encounter velocity |
| w         | 215 km/s | Total relative velocity |
| sigma_vy  | 1 km/s | Intrinsic stream dispersion (GD-1-like) |
| b         | 0 | Impact parameter (head-on) |
| gamma^2   | 2 | NFW host potential |

## Scripts

| Script | Description |
|--------|-------------|
| `subhalo_mass_size.py` | CDM subhalo mass--size relation with tidal stripping |
| `velocity_kick_cdm_v2.py` | Velocity kick profiles (Delta v_y, Delta v_z) for 4 masses |
| `velocity_kick_cdm_compare.py` | Effect of relative velocity on kick amplitude |
| `velocity_stream_perturbed_1kms.py` | Single subhalo impact on stream with sigma = 1 km/s |
| `velocity_multi_perturb_1kms.py` | 10 random subhalo impacts |
| `dispersion_after_perturb.py` | Local velocity dispersion (sliding window) after perturbation |
| `dispersion_residual.py` | Residual dispersion after subtracting velocity track |
| `velocity_evolution.py` | Time evolution of gap and velocity dispersion (phase mixing) |

## Plots

### Velocity kick profiles
![Velocity kicks](velocity_kick_cdm.png)

### Single subhalo impact (sigma = 1 km/s)
![Single impact](velocity_stream_perturbed_1kms.png)

### 10 subhalo impacts
![Multiple impacts](velocity_multi_perturb_1kms.png)

### Residual dispersion after track subtraction
![Residual dispersion](dispersion_residual.png)

### Time evolution (phase mixing)
![Time evolution](velocity_evolution.png)

### CDM mass--size relation
![Mass-size relation](subhalo_mass_size.png)

## Requirements

```
numpy
matplotlib
```

## References

- Erkal & Belokurov (2015), MNRAS 450, 1136: "Forensics of subhalo-stream encounters: the three phases of gap growth"
- Dutton & Maccio (2014), MNRAS 441, 3359: concentration--mass relation
- Penarrubia et al. (2008), ApJ 673, 226: NFW tidal tracks
- Erkal et al. (2016), MNRAS 463, 102: subhalo mass--size relation for streams
