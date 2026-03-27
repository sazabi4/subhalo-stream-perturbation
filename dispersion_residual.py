"""
Compute velocity dispersion after subtracting the systematic velocity track
(the total kick profile) from the perturbed stream.

This mimics what observers do: fit a smooth v_y(phi1) and measure scatter around it.
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

G = 4.300e-3
rho_crit = 127.4
h = 0.678
r0 = 20e3
v_y = 190.0
sigma_vy = 1.0

w_perp = 100.0
w_par = v_y
w = np.sqrt(w_par**2 + w_perp**2)
b = 0.0

def concentration_dm14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 * h / 1e12))

def rs_stripped_nfw(M_bound, f_b=0.03):
    M_infall = M_bound / f_b
    c = concentration_dm14(M_infall)
    r200_kpc = (3 * M_infall / (800 * np.pi * rho_crit))**(1./3.)
    rmax_kpc = 2.163 * r200_kpc / c
    mu_R, eta_R = 0.553, 0.468
    rmax_ratio = 2**mu_R * f_b**eta_R / (1 + f_b)**mu_R
    return rmax_kpc * rmax_ratio / 2.163 * 1e3

def velocity_kick_vy(y_pc, M, rs, impact_y_pc):
    dy = y_pc - impact_y_pc
    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * dy**2)
    return -2 * G * M * w_perp**2 * dy / denom

masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']
rs_values = {M: rs_stripped_nfw(M) for M in masses}

N_impacts = 10
np.random.seed(12)
impact_phi1 = np.random.uniform(-25, 25, N_impacts)
impact_y_pc = np.radians(impact_phi1) * r0

N_stars = 10000
np.random.seed(42)
phi1_stars = np.random.uniform(-30, 30, N_stars)
y_stars = np.radians(phi1_stars) * r0
vy_intrinsic = np.random.normal(0, sigma_vy, N_stars)

fig, axes = plt.subplots(4, 2, figsize=(14, 16))

print(f"{'M [Msun]':>12s} {'sigma_int':>10s} {'sigma_obs':>10s} "
      f"{'sigma_resid':>12s} {'sigma_obs/int':>14s} {'sigma_resid/int':>16s}")
print("-" * 80)

for i, M in enumerate(masses):
    rs = rs_values[M]
    peak_kick = G * M * w_perp / (w**2 * rs)

    # Total kick at each star position
    total_kick = np.zeros(N_stars)
    for j in range(N_impacts):
        total_kick += velocity_kick_vy(y_stars, M, rs, impact_y_pc[j])
    vy_perturbed = vy_intrinsic + total_kick

    # The "track" = total analytic kick profile (what the black line shows)
    # This is the systematic velocity shift at each star's position
    # Residual = perturbed - track = intrinsic (if track is perfect)
    vy_residual = vy_perturbed - total_kick  # = vy_intrinsic (perfect track)

    # But in practice, you'd estimate the track from the data with binning.
    # Let's do that: bin the perturbed velocities and subtract the binned mean.
    bin_width = 2.0  # degrees
    bin_edges = np.arange(-30, 30 + bin_width, bin_width)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    bin_means = np.zeros(len(bin_centers))
    for k in range(len(bin_centers)):
        mask = (phi1_stars >= bin_edges[k]) & (phi1_stars < bin_edges[k+1])
        if np.sum(mask) > 0:
            bin_means[k] = np.mean(vy_perturbed[mask])

    # Interpolate binned track to each star position
    track_interp = np.interp(phi1_stars, bin_centers, bin_means)
    vy_residual_binned = vy_perturbed - track_interp

    sigma_obs = np.std(vy_perturbed)
    sigma_resid = np.std(vy_residual_binned)

    print(f"{M:12.0e} {sigma_vy:10.3f} {sigma_obs:10.3f} "
          f"{sigma_resid:12.3f} {sigma_obs/sigma_vy:14.3f} {sigma_resid/sigma_vy:16.3f}")

    # --- Left panel: scatter plot ---
    ax = axes[i, 0]
    # Gray: unperturbed v_y - 0 (flat track)
    ax.scatter(phi1_stars, vy_intrinsic, s=1, alpha=0.15, c='gray',
               label=r'Unperturbed: $v_y - 0$', rasterized=True)
    # Colored: perturbed v_y - v_track(phi1)
    ax.scatter(phi1_stars, vy_residual_binned, s=1, alpha=0.4, c=colors[i],
               label=r'Perturbed: $v_y - v_{\rm track}(\phi_1)$', rasterized=True)

    ax.axhline(0, color='gray', ls='--', lw=0.5)

    ax.set_ylabel(r'residual $v_y$ [km/s]', fontsize=11)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs:.0f}$ pc',
        fontsize=11
    )
    ax.set_xlim(-30, 30)
    ax.set_ylim(-4, 4)
    if i == 0:
        ax.legend(fontsize=8, loc='upper right', markerscale=5)

    # --- Right panel: histogram comparison ---
    ax = axes[i, 1]
    sigma_intrinsic_meas = np.std(vy_intrinsic)
    bins_hist = np.linspace(-4, 4, 80)
    ax.hist(vy_intrinsic, bins=bins_hist, alpha=0.4, color='gray',
            density=True, label=rf'Unperturbed ($\sigma={sigma_intrinsic_meas:.2f}$)')
    ax.hist(vy_residual_binned, bins=bins_hist, alpha=0.5, color=colors[i],
            density=True, label=rf'Perturbed $-$ track ($\sigma={sigma_resid:.2f}$)')

    # Overplot intrinsic Gaussian
    x_gauss = np.linspace(-4, 4, 200)
    ax.plot(x_gauss, 1/(sigma_vy*np.sqrt(2*np.pi)) * np.exp(-x_gauss**2/(2*sigma_vy**2)),
            'k--', lw=1.5, label=rf'Intrinsic $\sigma={sigma_vy}$ km/s')

    ax.set_ylabel('Density', fontsize=11)
    ax.set_title('Velocity distribution', fontsize=11)
    ax.legend(fontsize=8)
    ax.set_xlim(-4, 4)

axes[-1, 0].set_xlabel(r'$\phi_1$ [deg]', fontsize=11)
axes[-1, 1].set_xlabel(r'$v_y$ [km/s]', fontsize=11)

fig.suptitle(
    rf'Residual dispersion after subtracting binned velocity track ($\pm {bin_width/2}°$ bins)'
    '\n'
    rf'$\sigma_{{\rm intrinsic}} = {sigma_vy}$ km/s, 10 impacts, $r_0 = 20$ kpc',
    fontsize=13, y=1.01
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/dispersion_residual.png',
            dpi=150, bbox_inches='tight')
print("\nSaved dispersion_residual.png")
