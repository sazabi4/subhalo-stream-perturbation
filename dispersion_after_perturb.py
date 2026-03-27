"""
Compute the observed velocity dispersion of the stream after perturbation,
both globally and as a function of phi1 (sliding window).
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

# --- Sliding window dispersion ---
window_half = 2.0  # degrees
phi1_centers = np.linspace(-27, 27, 100)

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
axes_flat = axes.flatten()

print(f"\n{'M [Msun]':>12s} {'sigma_intrinsic':>16s} {'sigma_observed':>16s} "
      f"{'sigma_kick':>12s} {'sigma_obs/sigma_int':>20s}")
print("-" * 80)

for i, M in enumerate(masses):
    rs = rs_values[M]
    ax = axes_flat[i]

    total_kick = np.zeros(N_stars)
    for j in range(N_impacts):
        total_kick += velocity_kick_vy(y_stars, M, rs, impact_y_pc[j])
    vy_perturbed = vy_intrinsic + total_kick

    # Global dispersions
    sigma_obs = np.std(vy_perturbed)
    sigma_kick = np.std(total_kick)

    print(f"{M:12.0e} {sigma_vy:16.3f} {sigma_obs:16.3f} "
          f"{sigma_kick:12.3f} {sigma_obs/sigma_vy:20.3f}")

    # Sliding window dispersion
    sigma_local_unpert = []
    sigma_local_pert = []
    for phi_c in phi1_centers:
        mask = np.abs(phi1_stars - phi_c) < window_half
        if np.sum(mask) > 10:
            sigma_local_unpert.append(np.std(vy_intrinsic[mask]))
            sigma_local_pert.append(np.std(vy_perturbed[mask]))
        else:
            sigma_local_unpert.append(np.nan)
            sigma_local_pert.append(np.nan)

    ax.plot(phi1_centers, sigma_local_unpert, 'gray', lw=2, label='Intrinsic')
    ax.plot(phi1_centers, sigma_local_pert, color=colors[i], lw=2, label='After 10 impacts')
    ax.axhline(sigma_vy, color='gray', ls='--', lw=0.5)
    ax.axhline(sigma_obs, color=colors[i], ls='--', lw=0.5, alpha=0.5)

    # Mark impact locations
    for j in range(N_impacts):
        ax.axvline(impact_phi1[j], color='gray', ls=':', lw=0.3, alpha=0.4)

    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$:  '
        rf'$\sigma_{{\rm obs}} = {sigma_obs:.3f}$ km/s  '
        rf'($\sigma_{{\rm int}} = {sigma_vy}$, ratio = {sigma_obs/sigma_vy:.2f})',
        fontsize=11
    )
    ax.set_ylabel(r'$\sigma_{v_y}$ [km/s]', fontsize=12)
    ax.set_xlim(-28, 28)
    ax.tick_params(labelsize=11)

    if i == 0:
        ax.legend(fontsize=9)

for ax in axes_flat[2:]:
    ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=12)

fig.suptitle(
    rf'Local velocity dispersion (sliding window $\pm {window_half}°$) after 10 subhalo impacts'
    '\n'
    rf'$\sigma_{{\rm intrinsic}} = {sigma_vy}$ km/s, $r_0 = 20$ kpc, $w = {w:.0f}$ km/s',
    fontsize=13, y=1.02
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/dispersion_after_perturb.png',
            dpi=150, bbox_inches='tight')
print("\nSaved dispersion_after_perturb.png")

# Also print the quadrature check
print(f"\nQuadrature check: sigma_obs = sqrt(sigma_int^2 + sigma_kick^2)")
for M in masses:
    rs = rs_values[M]
    total_kick = np.zeros(N_stars)
    for j in range(N_impacts):
        total_kick += velocity_kick_vy(y_stars, M, rs, impact_y_pc[j])
    vy_perturbed = vy_intrinsic + total_kick
    sigma_obs = np.std(vy_perturbed)
    sigma_kick = np.std(total_kick)
    sigma_quad = np.sqrt(sigma_vy**2 + sigma_kick**2)
    print(f"  M={M:.0e}: sigma_obs={sigma_obs:.4f}, sqrt(1^2+{sigma_kick:.4f}^2)={sigma_quad:.4f}")
