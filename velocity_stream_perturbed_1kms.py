"""
Stream stars with sigma_vy = 1 km/s + single subhalo perturbation.
Uses NFW + tidal stripping mass-size relation (f_b = 0.03).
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
sigma_vy = 1.0  # GD-1-like cold stream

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

masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']
rs_values = {M: rs_stripped_nfw(M) for M in masses}

np.random.seed(42)
N_stars = 5000
phi1_stars = np.random.uniform(-30, 30, N_stars)
y_stars = np.radians(phi1_stars) * r0
vy_intrinsic = np.random.normal(0, sigma_vy, N_stars)

fig, axes = plt.subplots(4, 2, figsize=(14, 16))

for i, M in enumerate(masses):
    rs = rs_values[M]
    rs_deg = np.degrees(rs / r0)
    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_stars**2)
    Delta_vy = -2 * G * M * w_perp**2 * y_stars / denom
    peak_kick = G * M * w_perp / (w**2 * rs)
    vy_perturbed = vy_intrinsic + Delta_vy

    phi1_line = np.linspace(-30, 30, 1000)
    y_line = np.radians(phi1_line) * r0
    denom_line = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_line**2)
    kick_line = -2 * G * M * w_perp**2 * y_line / denom_line

    ax = axes[i, 0]
    ax.scatter(phi1_stars, vy_intrinsic, s=1, alpha=0.3, c='gray',
               label='Unperturbed', rasterized=True)
    ax.scatter(phi1_stars, vy_perturbed, s=1, alpha=0.4, c=colors[i],
               label='Perturbed', rasterized=True)
    ax.plot(phi1_line, kick_line, 'k-', lw=1.5, alpha=0.7, label=r'$\Delta v_y$ profile')
    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.set_ylabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs:.0f}$ pc,  '
        rf'peak kick = {peak_kick:.3f} km/s',
        fontsize=11
    )
    ax.set_xlim(-30, 30)
    ylim = max(3 * sigma_vy, 3 * peak_kick, 1.0)
    ax.set_ylim(-ylim, ylim)
    if i == 0:
        ax.legend(fontsize=8, loc='upper right', markerscale=5)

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

axes[-1, 0].set_xlabel(r'$\phi_1$ [deg]', fontsize=11)
axes[-1, 1].set_xlabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)

fig.suptitle(
    rf'Stream stars ($\sigma_{{v_y}} = {sigma_vy}$ km/s) + subhalo perturbation'
    '\n'
    rf'NFW + tidal stripping ($f_b = 0.03$), $r_0 = 20$ kpc, $w = {w:.0f}$ km/s',
    fontsize=14, y=1.01
)
plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_stream_perturbed_1kms.png',
            dpi=150, bbox_inches='tight')
print("Saved velocity_stream_perturbed_1kms.png")

print(f"\n{'M [Msun]':>12s} {'r_s [pc]':>10s} {'peak kick':>12s} {'kick/sigma':>12s}")
print("-" * 50)
for M in masses:
    rs = rs_values[M]
    pk = G * M * w_perp / (w**2 * rs)
    print(f"{M:12.0e} {rs:10.1f} {pk:12.4f} {pk/sigma_vy:12.3f}")
