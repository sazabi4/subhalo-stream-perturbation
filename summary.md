# Subhalo-Stream Perturbation: Summary of Key Results

## Framework
- **Paper**: Erkal & Belokurov (2015), "Forensics of subhalo-stream encounters: the three phases of gap growth"
- **Method**: Impulse approximation -- subhalo flies by fast, imparts a velocity kick, then stream evolves in the host potential
- **Stream model**: GD-1-like cold stream at r_0 = 20 kpc, v_y = 190 km/s, sigma_vy = 1 km/s

## CDM Subhalo Mass-Size Relation
- NFW field halos with Dutton & Maccio (2014) concentration-mass relation
- Tidal stripping via Penarrubia et al. tidal tracks, f_b = 0.03 (97% mass loss)
- **M_bound is the present-day bound mass** (mass at encounter); M_infall = M_bound/f_b

| M_bound [Msun] | r_s [pc] | r_s [deg] | Peak kick [km/s] | kick/sigma |
|-----------------|----------|-----------|-------------------|------------|
| 10^5            | 29       | 0.08      | 0.032             | 0.032      |
| 10^6            | 80       | 0.23      | 0.116             | 0.116      |
| 10^7            | 218      | 0.62      | 0.428             | 0.428      |
| 10^8            | 592      | 1.70      | 1.574             | 1.574      |

## Key Findings

### 1. Velocity kicks scale as ~ GM w_perp / (w^2 r_s)
- M <= 10^6: kicks are < 12% of intrinsic dispersion -- undetectable in individual stars
- M = 10^7: kicks are ~43% of sigma -- marginally detectable
- M = 10^8: kicks exceed sigma by 60% -- clearly detectable

### 2. Multiple (10) impacts with random positions
- RMS velocity from kicks: 0.014, 0.090, 0.579, 3.526 km/s for 10^5-10^8
- For M <= 10^6: total perturbation is negligible compared to sigma = 1 km/s
- For M = 10^7: sigma_obs/sigma_int = 1.16 (16% increase)
- For M = 10^8: sigma_obs/sigma_int = 3.65 (dominant over intrinsic)

### 3. Subhalo kicks are coherent, not heating (at t=0)
- Immediately after impact, the velocity kick shifts the track but does NOT increase dispersion
- After subtracting the binned velocity track, residual sigma = sigma_intrinsic for all masses
- This means: if you can measure the track, the kicks don't heat the stream

### 4. Phase mixing converts coherent kicks to heating over time
- t_orbital ~ 73 Myr: compression phase ends, gap starts expanding
- By ~500 Myr: sigma in gap region rises from 1.0 to ~1.3 km/s (30% increase)
- By ~1.5 Gyr: sigma in gap region reaches ~1.45 km/s
- Outside the gap: sigma remains at intrinsic 1.0 km/s
- t_caustic ~ 4.3 Gyr: gap becomes fully depleted

## Fiducial Parameters
- r_0 = 20 kpc (stream orbital radius)
- v_y = 190 km/s (stream orbital velocity)
- w_perp = 100 km/s (perpendicular relative velocity)
- w = 215 km/s (total relative velocity, w^2 = w_perp^2 + v_y^2)
- b = 0 (head-on impact)
- sigma_vy = 1 km/s (GD-1-like cold stream)
- gamma^2 = 2 (NFW host potential)
