"""
Velocity kicks and perturbed stream plots using CDM mass-size relation
with NFW field halos + Penarrubia tidal stripping (f_b = 0.03).

Two figures:
1. velocity_kick_cdm.png - Delta v_y and Delta v_z vs phi1
2. velocity_stream_perturbed.png - stream stars with dispersion + kick
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

# --- Constants ---
G = 4.300e-3       # pc (km/s)^2 / Msun
rho_crit = 127.4   # Msun / kpc^3
h = 0.678

# --- Stream parameters ---
r0 = 20e3      # 20 kpc [pc]
v_y = 190.0    # circular velocity [km/s]
sigma_vy = 2.0 # velocity dispersion [km/s]

# --- Impact geometry ---
w_perp = 100.0
w_par = v_y
w = np.sqrt(w_par**2 + w_perp**2)
b = 0.0
alpha = 0.0


# --- NFW + tidal stripping mass-size relation ---
def concentration_dm14(M200):
    log_M_scaled = np.log10(M200 * h / 1e12)
    log_c = 0.905 - 0.101 * log_M_scaled
    return 10**log_c

def f_nfw(x):
    return np.log(1 + x) - x / (1 + x)

def rs_stripped_nfw(M_bound, f_b=0.03):
    """
    Compute Plummer-equivalent r_s [pc] for a tidally stripped NFW subhalo.
    Uses Dutton & Maccio (2014) c-M relation + Penarrubia tidal track.
    Returns r_s ~ r_s_NFW of the stripped remnant.
    """
    M_infall = M_bound / f_b
    c = concentration_dm14(M_infall)
    r200_kpc = (3 * M_infall / (800 * np.pi * rho_crit))**(1./3.)
    rs_kpc = r200_kpc / c
    rmax_kpc = 2.163 * rs_kpc

    # Penarrubia tidal track (NFW cuspy)
    mu_R, eta_R = 0.553, 0.468
    rmax_ratio = 2**mu_R * f_b**eta_R / (1 + f_b)**mu_R
    rmax_stripped = rmax_kpc * rmax_ratio
    rs_stripped = rmax_stripped / 2.163

    return rs_stripped * 1e3  # convert to pc


# --- Subhalo masses ---
masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

# Pre-compute r_s for each mass
rs_values = {M: rs_stripped_nfw(M) for M in masses}

print("Mass-size relation (NFW + tidal stripping, f_b=0.03):")
print(f"{'M [Msun]':>12s} {'r_s [pc]':>10s} {'r_s [deg]':>10s}")
print("-" * 35)
for M in masses:
    rs = rs_values[M]
    rs_deg = np.degrees(rs / r0)
    print(f"{M:12.0e} {rs:10.1f} {rs_deg:10.3f}")

# ============================================================
# FIGURE 1: velocity_kick_cdm.png
# ============================================================
phi1_deg = np.linspace(-40, 40, 5000)
y_pc = np.radians(phi1_deg) * r0

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
axes_flat = axes.flatten()

for i, M in enumerate(masses):
    rs = rs_values[M]
    ax = axes_flat[i]

    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_pc**2)
    Delta_vy = -2 * G * M * w_perp**2 * y_pc / denom
    Delta_vz = -2 * G * M * y_pc * w_perp * w_par / denom

    peak_vy = G * M * w_perp / (w**2 * rs)
    half_width_deg = np.degrees(w / w_perp * rs / r0)
    rs_deg = np.degrees(rs / r0)

    ax.plot(phi1_deg, Delta_vy, color=colors[i], lw=2, label=r'$\Delta v_y$ (along stream)')
    ax.plot(phi1_deg, Delta_vz, color=colors[i], lw=2, ls='--', label=r'$\Delta v_z$ (perp. to plane)')
    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.axvline(half_width_deg, color='gray', ls=':', lw=0.8, alpha=0.5)
    ax.axvline(-half_width_deg, color='gray', ls=':', lw=0.8, alpha=0.5)

    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs:.0f}$ pc $= {rs_deg:.2f}°$,  '
        rf'half-width $= {half_width_deg:.1f}°$',
        fontsize=11
    )
    ax.set_ylabel(r'$\Delta v$ [km/s]', fontsize=12)
    ax.tick_params(labelsize=11)
    ax.set_xlim(-40, 40)

    ax.annotate(
        rf'peak $|\Delta v_y|$ = {peak_vy:.4f} km/s',
        xy=(0.97, 0.97), xycoords='axes fraction',
        ha='right', va='top', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.3', fc='white', alpha=0.8)
    )

    if i == 0:
        ax.legend(fontsize=9, loc='lower right')

for ax in axes_flat[2:]:
    ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=12)

fig.suptitle(
    r'Velocity kicks from CDM subhalos (NFW + tidal stripping, $f_b = 0.03$)'
    '\n'
    rf'$r_0 = 20$ kpc, $v_y = 190$ km/s, $w_\perp = {w_perp:.0f}$ km/s, $w = {w:.0f}$ km/s, $b = 0$',
    fontsize=13, y=1.02
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_kick_cdm.png',
            dpi=150, bbox_inches='tight')
print("\nSaved velocity_kick_cdm.png")

# ============================================================
# FIGURE 2: velocity_stream_perturbed.png
# ============================================================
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

    # Left: v_y vs phi1
    ax = axes[i, 0]
    ax.scatter(phi1_stars, vy_intrinsic, s=1, alpha=0.3, c='gray',
               label='Unperturbed', rasterized=True)
    ax.scatter(phi1_stars, vy_perturbed, s=1, alpha=0.4, c=colors[i],
               label='Perturbed', rasterized=True)

    # Analytic kick profile
    phi1_line = np.linspace(-30, 30, 1000)
    y_line = np.radians(phi1_line) * r0
    denom_line = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_line**2)
    kick_line = -2 * G * M * w_perp**2 * y_line / denom_line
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

    # Right: histogram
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
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_stream_perturbed.png',
            dpi=150, bbox_inches='tight')
print("Saved velocity_stream_perturbed.png")

# Signal-to-noise summary
print(f"\n{'M [Msun]':>12s} {'r_s [pc]':>10s} {'peak kick':>12s} {'kick/sigma':>12s}")
print("-" * 50)
for M in masses:
    rs = rs_values[M]
    pk = G * M * w_perp / (w**2 * rs)
    print(f"{M:12.0e} {rs:10.1f} {pk:12.4f} {pk/sigma_vy:12.3f}")
