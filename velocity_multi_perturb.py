"""
Stream stars perturbed by 10 subhalo encounters at random phi1 locations.
Each panel shows a different subhalo mass (all 10 impacts use the same mass).
Uses NFW + tidal stripping mass-size relation (f_b = 0.03).
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

# --- Constants ---
G = 4.300e-3
rho_crit = 127.4
h = 0.678

# --- Stream parameters ---
r0 = 20e3
v_y = 190.0
sigma_vy = 2.0

# --- Impact geometry ---
w_perp = 100.0
w_par = v_y
w = np.sqrt(w_par**2 + w_perp**2)
b = 0.0

# --- NFW + tidal stripping ---
def concentration_dm14(M200):
    log_M_scaled = np.log10(M200 * h / 1e12)
    return 10**(0.905 - 0.101 * log_M_scaled)

def rs_stripped_nfw(M_bound, f_b=0.03):
    M_infall = M_bound / f_b
    c = concentration_dm14(M_infall)
    r200_kpc = (3 * M_infall / (800 * np.pi * rho_crit))**(1./3.)
    rs_kpc = r200_kpc / c
    rmax_kpc = 2.163 * rs_kpc
    mu_R, eta_R = 0.553, 0.468
    rmax_ratio = 2**mu_R * f_b**eta_R / (1 + f_b)**mu_R
    return rmax_kpc * rmax_ratio / 2.163 * 1e3  # pc

def velocity_kick_vy(y_pc, M, rs, impact_y_pc):
    """Delta v_y for a subhalo impact centered at impact_y_pc."""
    dy = y_pc - impact_y_pc
    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * dy**2)
    return -2 * G * M * w_perp**2 * dy / denom

# --- Setup ---
masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']
rs_values = {M: rs_stripped_nfw(M) for M in masses}

N_impacts = 10
np.random.seed(12)
# Random impact locations in phi1 (same for all masses for comparison)
impact_phi1 = np.random.uniform(-25, 25, N_impacts)
impact_y_pc = np.radians(impact_phi1) * r0

# Stars
N_stars = 5000
np.random.seed(42)
phi1_stars = np.random.uniform(-30, 30, N_stars)
y_stars = np.radians(phi1_stars) * r0
vy_intrinsic = np.random.normal(0, sigma_vy, N_stars)

# --- Figure ---
fig, axes = plt.subplots(4, 2, figsize=(14, 16))

for i, M in enumerate(masses):
    rs = rs_values[M]
    rs_deg = np.degrees(rs / r0)
    peak_kick = G * M * w_perp / (w**2 * rs)

    # Accumulate kicks from all 10 impacts
    total_kick = np.zeros(N_stars)
    for j in range(N_impacts):
        total_kick += velocity_kick_vy(y_stars, M, rs, impact_y_pc[j])

    vy_perturbed = vy_intrinsic + total_kick

    # Also compute analytic total kick on a fine grid
    phi1_line = np.linspace(-30, 30, 2000)
    y_line = np.radians(phi1_line) * r0
    total_kick_line = np.zeros_like(phi1_line)
    for j in range(N_impacts):
        total_kick_line += velocity_kick_vy(y_line, M, rs, impact_y_pc[j])

    # Left: v_y vs phi1
    ax = axes[i, 0]
    ax.scatter(phi1_stars, vy_intrinsic, s=1, alpha=0.2, c='gray',
               label='Unperturbed', rasterized=True)
    ax.scatter(phi1_stars, vy_perturbed, s=1, alpha=0.4, c=colors[i],
               label='After 10 impacts', rasterized=True)
    ax.plot(phi1_line, total_kick_line, 'k-', lw=1.2, alpha=0.7,
            label='Total kick profile')

    # Mark impact locations
    for j in range(N_impacts):
        ax.axvline(impact_phi1[j], color='gray', ls=':', lw=0.3, alpha=0.4)

    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.set_ylabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs:.0f}$ pc,  '
        rf'single peak = {peak_kick:.3f} km/s',
        fontsize=11
    )
    ax.set_xlim(-30, 30)
    ylim = max(3 * sigma_vy, 3 * np.max(np.abs(total_kick)), 1.0)
    ax.set_ylim(-ylim, ylim)
    if i == 0:
        ax.legend(fontsize=8, loc='upper right', markerscale=5)

    # Right: histogram
    ax = axes[i, 1]
    bins = np.linspace(-ylim, ylim, 60)
    ax.hist(vy_intrinsic, bins=bins, alpha=0.5, color='gray',
            density=True, label='Unperturbed')
    ax.hist(vy_perturbed, bins=bins, alpha=0.5, color=colors[i],
            density=True, label='After 10 impacts')
    ax.set_ylabel('Density', fontsize=11)
    ax.set_title(rf'Velocity distribution ($\sigma_{{v_y}} = {sigma_vy}$ km/s)', fontsize=11)
    ax.axvline(0, color='gray', ls='--', lw=0.5)
    if i == 0:
        ax.legend(fontsize=9)

axes[-1, 0].set_xlabel(r'$\phi_1$ [deg]', fontsize=11)
axes[-1, 1].set_xlabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)

fig.suptitle(
    rf'Stream perturbed by 10 subhalo impacts at random $\phi_1$ locations'
    '\n'
    rf'NFW + tidal stripping ($f_b = 0.03$), $r_0 = 20$ kpc, $w = {w:.0f}$ km/s, '
    rf'$\sigma_{{v_y}} = {sigma_vy}$ km/s',
    fontsize=13, y=1.01
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_multi_perturb.png',
            dpi=150, bbox_inches='tight')
print("Saved velocity_multi_perturb.png")

# Stats
print(f"\n{'M [Msun]':>12s} {'r_s [pc]':>10s} {'1-kick peak':>12s} "
      f"{'rms(total kick)':>16s} {'rms/sigma':>10s}")
print("-" * 65)
for M in masses:
    rs = rs_values[M]
    pk = G * M * w_perp / (w**2 * rs)
    total = np.zeros(N_stars)
    for j in range(N_impacts):
        total += velocity_kick_vy(y_stars, M, rs, impact_y_pc[j])
    rms = np.std(total)
    print(f"{M:12.0e} {rs:10.1f} {pk:12.4f} {rms:16.4f} {rms/sigma_vy:10.3f}")
