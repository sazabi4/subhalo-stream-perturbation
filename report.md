# Report: Subhalo Perturbation of Stellar Streams

## 1. Introduction

This report documents a series of calculations exploring how CDM subhalo encounters perturb cold stellar streams, following the impulse approximation framework of Erkal & Belokurov (2015, MNRAS 450, 1136). The goal is to understand the velocity signatures of subhalo impacts on GD-1-like streams and assess their detectability.

All calculations assume a stream at orbital radius r_0 = 20 kpc with orbital velocity v_y = 190 km/s and intrinsic velocity dispersion sigma_vy = 1 km/s. The subhalo encounters have perpendicular relative velocity w_perp = 100 km/s and total relative velocity w = 215 km/s.

---

## 2. CDM Subhalo Mass-Size Relation

**Script**: `subhalo_mass_size.py`
**Plot**: `subhalo_mass_size.png`

We adopt a physically motivated mass-size relation for CDM subhalos:

1. **Infall halo**: NFW profile with concentration from Dutton & Maccio (2014):
   log10(c) = 0.905 - 0.101 * log10(M_infall * h / 10^12)

2. **Tidal stripping**: Penarrubia et al. tidal tracks for NFW halos:
   r_max/r_max,0 = 2^0.553 * f_b^0.468 / (1 + f_b)^0.553
   where f_b = M_bound/M_infall = 0.03 (97% mass stripped)

3. **Scale radius**: r_s = r_max / 2.163 (NFW relation)

This gives:

| M_bound [Msun] | M_infall [Msun] | r_s [pc] | r_s [deg at 20 kpc] |
|-----------------|-----------------|----------|---------------------|
| 10^5            | 3.3 x 10^6      | 29       | 0.08                |
| 10^6            | 3.3 x 10^7      | 80       | 0.23                |
| 10^7            | 3.3 x 10^8      | 218      | 0.62                |
| 10^8            | 3.3 x 10^9      | 592      | 1.70                |

The plot shows r_s and V_max vs M_bound for different stripping fractions (f_b = 0.01, 0.03, 0.1), compared to field halo values and the Erkal et al. (2016) Plummer relation. Our f_b = 0.03 values are consistent with those used in Erkal & Belokurov (2015) at M = 10^7 and 10^8.

**Note on mass definition**: M_bound is the present-day bound mass of the subhalo at the time of the stream encounter. This is the mass that generates the gravitational kick. M_infall (the peak/infall mass) is only used to determine the NFW concentration and hence the scale radius.

An earlier version used the Erkal et al. (2016) Plummer relation r_s = 1.62 kpc * (M/10^8)^0.5, which gives larger sizes (e.g., 512 pc at 10^7 vs 218 pc). The NFW + tidal stripping approach is more physically grounded and gives smaller, more realistic sizes.

**Additional plot**: `rs_mass_relation.png` shows the earlier Erkal+2016 Plummer mass-size relation for reference.

---

## 3. Velocity Kick Profiles

**Script**: `velocity_kick_cdm_v2.py`
**Plot**: `velocity_kick_cdm.png`

The impulse approximation (Erkal & Belokurov 2015, Eqs. 1-3) gives the velocity kick at each position along the stream. For a head-on encounter (b = 0):

- Delta_v_y (along stream): antisymmetric S-shaped profile, peak amplitude ~ GM * w_perp / (w^2 * r_s)
- Delta_v_z (perpendicular to orbital plane): symmetric dip, peak at impact site

The plot shows both components for M = 10^5, 10^6, 10^7, 10^8 Msun:

| M [Msun] | Peak |Delta_v_y| [km/s] | Angular half-width [deg] |
|-----------|--------------------------|--------------------------|
| 10^5      | 0.032                    | 0.08                     |
| 10^6      | 0.116                    | 0.23                     |
| 10^7      | 0.428                    | 0.62                     |
| 10^8      | 1.574                    | 1.70                     |

The half-width of the kick profile is set by r_s/r_0 in radians, which equals the angular scale radius. More massive subhalos produce both stronger and wider kicks.

---

## 4. Dependence on Relative Velocity

**Script**: `velocity_kick_cdm_compare.py`
**Plot**: `velocity_kick_cdm_compare.png`

The velocity kick scales as Delta_v ~ 1/w. Halving the total relative velocity (w = 215 -> 107 km/s, keeping the same w_perp/w_par ratio) approximately doubles the peak kick amplitude. The plot shows side-by-side comparison for all four masses.

---

## 5. Single Subhalo Impact on Stream Stars

**Script**: `velocity_stream_perturbed_1kms.py`
**Plot**: `velocity_stream_perturbed_1kms.png`

5000 stream stars with sigma_vy = 1 km/s are perturbed by a single subhalo at phi1 = 0. Left panels show v_y vs phi1 scatter plots (gray = unperturbed, colored = perturbed, black line = kick profile). Right panels show velocity histograms.

Key observations:
- **M = 10^5**: Kick (0.032 km/s) is invisible against sigma = 1 km/s noise
- **M = 10^6**: Kick (0.116 km/s) produces subtle track shift, histogram unchanged
- **M = 10^7**: Kick (0.428 km/s) clearly shifts the track near impact, histogram slightly broadened
- **M = 10^8**: Kick (1.574 km/s) dominates over intrinsic dispersion, clear bimodal histogram

---

## 6. Multiple (10) Subhalo Impacts

**Script**: `velocity_multi_perturb_1kms.py`
**Plot**: `velocity_multi_perturb_1kms.png`

10 subhalos of the same mass impact the stream at random phi1 positions between -25 and +25 deg. The total kick is the superposition of all individual kicks (impulse approximation is linear).

| M [Msun] | Single peak [km/s] | RMS total kick [km/s] | RMS/sigma |
|-----------|---------------------|-----------------------|-----------|
| 10^5      | 0.032               | 0.014                 | 0.014     |
| 10^6      | 0.116               | 0.090                 | 0.090     |
| 10^7      | 0.428               | 0.579                 | 0.579     |
| 10^8      | 1.574               | 3.526                 | 3.526     |

For M = 10^7, 10 impacts create a complex velocity pattern that is clearly visible above the noise. For M = 10^8, the perturbation completely dominates the stream kinematics.

---

## 7. Local Velocity Dispersion After Perturbation

**Script**: `dispersion_after_perturb.py`
**Plot**: `dispersion_after_perturb.png`

The local velocity dispersion is measured in a sliding window of +/- 2 deg along the stream, comparing intrinsic (unperturbed) to observed (perturbed) dispersion.

| M [Msun] | sigma_obs [km/s] | sigma_obs / sigma_int |
|-----------|------------------|-----------------------|
| 10^5      | 1.000            | 1.00                  |
| 10^6      | 1.004            | 1.00                  |
| 10^7      | 1.157            | 1.16                  |
| 10^8      | 3.650            | 3.65                  |

The local dispersion spikes near impact locations for M >= 10^7. For M = 10^8, the local dispersion can reach 2-4 km/s near impacts.

**Important caveat**: This measures the "raw" dispersion including the systematic velocity track. The next section addresses what happens when the track is subtracted.

---

## 8. Residual Dispersion After Track Subtraction

**Script**: `dispersion_residual.py`
**Plot**: `dispersion_residual.png`

In practice, observers fit a smooth velocity track v_y(phi1) and measure the scatter around it. This analysis bins the perturbed velocities in 2-deg bins, computes the mean in each bin (the "track"), and subtracts it.

Key result: **After track subtraction, the residual dispersion equals the intrinsic dispersion for all masses.**

| M [Msun] | sigma_intrinsic | sigma_observed | sigma_residual | sigma_resid/sigma_int |
|-----------|-----------------|----------------|----------------|-----------------------|
| 10^5      | 1.000           | 1.000          | 1.000          | 1.000                 |
| 10^6      | 1.000           | 1.004          | 1.000          | 1.000                 |
| 10^7      | 1.000           | 1.157          | 1.003          | 1.003                 |
| 10^8      | 1.000           | 3.650          | 1.001          | 1.001                 |

Left panels show scatter plots: gray = unperturbed (v_y - 0), colored = perturbed - track. Right panels show histograms of both distributions overlaid with the intrinsic Gaussian.

**Physical interpretation**: At t = 0 (immediately after impact), the subhalo kicks are fully coherent -- they shift the velocity track but do not heat the stream. The velocity distribution at any given position is still a Gaussian with the same sigma_intrinsic, just shifted by Delta_v_y. This is because the kick depends only on position, not on the star's intrinsic velocity.

---

## 9. Time Evolution: From Coherent Kicks to Phase-Mixed Heating

**Script**: `velocity_evolution.py`
**Plot**: `velocity_evolution.png`

This is the crucial question: the coherent kick picture (Section 8) applies only at t = 0. Over time, stars move to new positions following the Erkal & Belokurov (2015) mapping:

    psi(psi0, t) = psi0 + f(t) * psi0 / (psi0^2 + B^2)

Each star retains its permanent velocity kick Delta_v_y(psi0), but is now located at position psi(psi0, t). When stars from different initial positions (with different kicks) overlap at the same final position, the local velocity dispersion increases. This is phase mixing.

Key timescales for M = 10^7:
- **t_orbital = 73 Myr**: transition from compression to expansion phase
- **t_caustic = 4275 Myr**: gap becomes fully depleted (caustic formation)
- **tau = 4548 Myr**: natural timescale of the perturbation

Time evolution of local sigma in the gap region (|phi1| < 2 deg):

| t [Myr] | Phase       | sigma(gap) [km/s] | sigma(outside) [km/s] |
|----------|-------------|--------------------|-----------------------|
| 0        | Impact      | 1.05               | 1.02                  |
| 50       | Compression | 1.03               | 1.05                  |
| 200      | Expansion   | 1.05               | 1.04                  |
| 500      | Expansion   | 1.28               | 1.03                  |
| 1500     | Expansion   | 1.45               | 1.03                  |
| 3000     | Expansion   | (depleted)         | 1.03                  |

The density panels (right column) show the gap forming and deepening. At t = 3000 Myr, the gap region is depleted of stars.

**Key conclusions**:
1. At t = 0, kicks are coherent and do not heat the stream
2. By ~500 Myr, phase mixing produces ~30% increase in sigma within the gap
3. By ~1.5 Gyr, sigma reaches ~45% above intrinsic in the gap
4. The heating is LOCAL (confined to the gap region); outside the gap, sigma remains at intrinsic
5. Eventually the gap empties completely as stars are expelled

---

## 10. Summary of Scripts and Plots

| Script | Output Plot | Description |
|--------|-------------|-------------|
| `subhalo_mass_size.py` | `subhalo_mass_size.png` | CDM mass-size relation with tidal stripping |
| `rs_mass_relation.py` | `rs_mass_relation.png` | Erkal+2016 Plummer mass-size relation |
| `velocity_kick_cdm_v2.py` | `velocity_kick_cdm.png` | Velocity kick profiles (Delta_v_y, Delta_v_z) for 4 masses |
| `velocity_kick_cdm_v2.py` | `velocity_stream_perturbed.png` | Stream stars + single impact (sigma = 2 km/s) |
| `velocity_kick_cdm_compare.py` | `velocity_kick_cdm_compare.png` | Full vs half relative velocity comparison |
| `velocity_stream_perturbed_1kms.py` | `velocity_stream_perturbed_1kms.png` | Single impact, sigma = 1 km/s |
| `velocity_multi_perturb_1kms.py` | `velocity_multi_perturb_1kms.png` | 10 impacts, sigma = 1 km/s |
| `dispersion_after_perturb.py` | `dispersion_after_perturb.png` | Local sigma (sliding window) after 10 impacts |
| `dispersion_residual.py` | `dispersion_residual.png` | Residual sigma after track subtraction |
| `velocity_evolution.py` | `velocity_evolution.png` | Time evolution of gap + velocity dispersion |
| `velocity_kick.py` | `velocity_kick_profile.png` | Initial simple velocity kick plot |
| `velocity_distribution.py` | `velocity_distribution.png` | Velocity histograms for kicked stars |
| `velocity_multi_perturb.py` | `velocity_multi_perturb.png` | 10 impacts, sigma = 2 km/s (superseded) |

---

## 11. Key Physical Takeaways

1. **Detectability threshold**: For a GD-1-like stream (sigma = 1 km/s), single subhalo impacts become detectable at M >= 10^7 Msun (kick/sigma ~ 0.4). With 10 impacts, M = 10^7 subhalos produce RMS perturbation of ~0.6 km/s.

2. **Coherent kicks vs heating**: Immediately after impact, subhalo kicks shift the velocity track but do not increase the intrinsic dispersion. If the track can be measured and subtracted, the residual scatter equals the original sigma.

3. **Phase mixing creates real heating**: Over timescales of ~500 Myr to ~1 Gyr, the coherent signal phase-mixes into genuine velocity dispersion increase. This heating is localized to the gap region.

4. **Mass-size degeneracy**: Larger M with larger r_s can produce similar kick amplitudes to smaller M with smaller r_s (since peak kick ~ M/r_s). The kick profile shape (angular width ~ r_s/r_0) helps break this degeneracy.

5. **Relative velocity matters**: Kick amplitude scales as ~1/w. Slower encounters produce stronger perturbations at the same subhalo mass.
