"""
Simulate stream stars with intrinsic velocity dispersion in v_y,
then apply subhalo kicks for M = 10^5, 10^6, 10^7, 10^8 Msun.
Show v_y vs phi1 before and after perturbation.
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

G = 4.300e-3  # pc (km/s)^2 / Msun
r0 = 20e3     # 20 kpc
v_y0 = 190.0  # mean stream velocity [km/s]
sigma_vy = 2.0  # velocity dispersion [km/s] (cold stream)

# Impact geometry
w_perp = 100.0
w_par = v_y0
w = np.sqrt(w_par**2 + w_perp**2)
b = 0.0

def r_s_plummer(M):
    return 1620.0 * (M / 1e8)**0.5

# Generate stars
np.random.seed(42)
N_stars = 5000
phi1_stars = np.random.uniform(-30, 30, N_stars)  # degrees
y_stars = np.radians(phi1_stars) * r0  # pc

# Intrinsic velocities
vy_intrinsic = np.random.normal(0, sigma_vy, N_stars)  # centered on 0 (subtract mean)

masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

fig, axes = plt.subplots(4, 2, figsize=(14, 16))

for i, M in enumerate(masses):
    rs = r_s_plummer(M)
    rs_deg = np.degrees(rs / r0)

    # Velocity kick
    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_stars**2)
    Delta_vy = -2 * G * M * w_perp**2 * y_stars / denom
    peak_kick = G * M * w_perp / (w**2 * rs)

    # Perturbed velocity (relative to mean)
    vy_perturbed = vy_intrinsic + Delta_vy

    # Left panel: v_y vs phi1
    ax = axes[i, 0]
    ax.scatter(phi1_stars, vy_intrinsic, s=1, alpha=0.3, c='gray', label='Unperturbed', rasterized=True)
    ax.scatter(phi1_stars, vy_perturbed, s=1, alpha=0.4, c=colors[i], label='Perturbed', rasterized=True)

    # Overlay the analytic kick profile
    phi1_line = np.linspace(-30, 30, 1000)
    y_line = np.radians(phi1_line) * r0
    denom_line = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_line**2)
    kick_line = -2 * G * M * w_perp**2 * y_line / denom_line
    ax.plot(phi1_line, kick_line, 'k-', lw=1.5, alpha=0.7, label=r'$\Delta v_y$ profile')

    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.set_ylabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs_deg:.2f}°$,  '
        rf'peak kick = {peak_kick:.3f} km/s',
        fontsize=11
    )
    ax.set_xlim(-30, 30)
    # Set y-limits based on the larger of dispersion or kick
    ylim = max(3 * sigma_vy, 3 * peak_kick, 1.0)
    ax.set_ylim(-ylim, ylim)
    if i == 0:
        ax.legend(fontsize=8, loc='upper right', markerscale=5)

    # Right panel: velocity histogram
    ax = axes[i, 1]
    bins = np.linspace(-ylim, ylim, 60)
    ax.hist(vy_intrinsic, bins=bins, alpha=0.5, color='gray',
            density=True, label='Unperturbed')
    ax.hist(vy_perturbed, bins=bins, alpha=0.5, color=colors[i],
            density=True, label='Perturbed')
    ax.set_ylabel('Density', fontsize=11)
    ax.set_title(rf'Velocity distribution ($\sigma_{{v_y}} = {sigma_vy}$ km/s)', fontsize=11)
    ax.axvline(0, color='gray', ls='--', lw=0.5)
    if i == 0:
        ax.legend(fontsize=9)

for ax in axes[-1, :]:
    ax.set_xlabel(r'$\phi_1$ [deg]' if ax == axes[-1, 0] else r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)

fig.suptitle(
    rf'Stream stars with $\sigma_{{v_y}} = {sigma_vy}$ km/s + subhalo perturbation'
    '\n'
    rf'$r_0 = 20$ kpc, $w = {w:.0f}$ km/s, $b = 0$',
    fontsize=14, y=1.01
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_stream_perturbed.png',
            dpi=150, bbox_inches='tight')
print("Saved velocity_stream_perturbed.png")

# Print signal-to-noise summary
print(f"\n{'M [Msun]':>12s} {'peak kick':>12s} {'sigma_vy':>10s} {'kick/sigma':>12s}")
print("-" * 50)
for M in masses:
    rs = r_s_plummer(M)
    pk = G * M * w_perp / (w**2 * rs)
    print(f"{M:12.0e} {pk:12.4f} {sigma_vy:10.1f} {pk/sigma_vy:12.3f}")
