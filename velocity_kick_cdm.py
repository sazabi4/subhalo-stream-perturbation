"""
Velocity kicks on stream stars for CDM-motivated subhalos at
M = 10^5, 10^6, 10^7, 10^8 Msun, using the Erkal et al. (2016)
mass-size relation: r_s = 1.62 kpc * (M / 10^8 Msun)^0.5

Following Erkal & Belokurov (2015) Eqs 1-3.
Stream at r0 = 20 kpc.
"""

import numpy as np
import matplotlib.pyplot as plt

# --- Constants ---
G = 4.300e-3  # pc (km/s)^2 / Msun

# --- Stream parameters ---
r0 = 20e3      # orbital radius [pc] (20 kpc)
v_y = 190.0    # circular velocity [km/s]

# --- Impact geometry (perpendicular, b=0) ---
w_perp = 100.0
w_par = v_y
w = np.sqrt(w_par**2 + w_perp**2)
alpha = 0.0
b = 0.0

# --- CDM mass-size relation (Erkal+2016) ---
def r_s_plummer(M):
    return 1620.0 * (M / 1e8)**0.5  # pc

# --- Subhalo masses ---
masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

# --- phi1 grid: wide enough to capture all profiles ---
phi1_deg = np.linspace(-40, 40, 5000)
y_pc = np.radians(phi1_deg) * r0  # convert to physical distance [pc]

# --- Plot ---
fig, axes = plt.subplots(2, 2, figsize=(13, 9))
axes = axes.flatten()

for i, M in enumerate(masses):
    rs = r_s_plummer(M)
    ax = axes[i]

    # Velocity kicks (Eqs 2, 3)
    denom = w * ((b**2 + rs**2) * w**2 + w_perp**2 * y_pc**2)
    Delta_vy = -2 * G * M * w_perp**2 * y_pc / denom
    Delta_vz = -2 * G * M * y_pc * w_perp * w_par / denom

    # Peak kick and half-width
    peak_vy = G * M * w_perp / (w**2 * rs)
    half_width_deg = np.degrees(w / w_perp * rs / r0)

    ax.plot(phi1_deg, Delta_vy, color=colors[i], lw=2, label=r'$\Delta v_y$ (along stream)')
    ax.plot(phi1_deg, Delta_vz, color=colors[i], lw=2, ls='--', label=r'$\Delta v_z$ (perp. to plane)')
    ax.axhline(0, color='gray', ls='--', lw=0.5)

    # Mark the half-width
    ax.axvline(half_width_deg, color='gray', ls=':', lw=0.8, alpha=0.5)
    ax.axvline(-half_width_deg, color='gray', ls=':', lw=0.8, alpha=0.5)

    rs_deg = np.degrees(rs / r0)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs_deg:.2f}°$,  '
        rf'half-width $= {half_width_deg:.1f}°$',
        fontsize=12
    )
    ax.set_ylabel(r'$\Delta v$ [km/s]', fontsize=12)
    ax.tick_params(labelsize=11)

    # Annotate peak kick
    ax.annotate(
        rf'peak $|\Delta v_y|$ = {peak_vy:.4f} km/s',
        xy=(0.97, 0.97), xycoords='axes fraction',
        ha='right', va='top', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.3', fc='white', alpha=0.8)
    )

    if i == 0:
        ax.legend(fontsize=9, loc='lower right')

    ax.set_xlim(-40, 40)

for ax in axes[2:]:
    ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=12)

fig.suptitle(
    r'Velocity kicks from CDM subhalos (Erkal+2016 mass-size relation)'
    '\n'
    rf'$r_0 = 20$ kpc, $v_y = 190$ km/s, $w_\perp = {w_perp:.0f}$ km/s, $b = 0$',
    fontsize=13, y=1.02
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_kick_cdm.png',
            dpi=150, bbox_inches='tight')
plt.show()

# --- Summary ---
print(f"\n{'M [Msun]':>12s} {'r_s [pc]':>10s} {'peak |Dv_y| [km/s]':>20s} {'peak |Dv_z| [km/s]':>20s} {'half-width [deg]':>18s}")
print("-" * 85)
for M in masses:
    rs = r_s_plummer(M)
    peak_vy = G * M * w_perp / (w**2 * rs)
    peak_vz = G * M * w_par / (w**2 * rs)
    hw = np.degrees(w / w_perp * rs / r0)
    print(f"{M:12.0e} {rs:10.0f} {peak_vy:20.5f} {peak_vz:20.5f} {hw:18.4f}")
