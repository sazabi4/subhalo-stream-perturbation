"""
Velocity distribution of stream stars after a subhalo kick.
Stars are uniformly distributed in phi1, then receive velocity
kicks from Erkal & Belokurov (2015) Eqs 1-3.
"""

import numpy as np
import matplotlib.pyplot as plt

# --- Constants and parameters (same as previous plot) ---
G = 4.300e-3  # pc (km/s)^2 / Msun

M_sub = 1e7         # subhalo mass [Msun]
r_s = 250.0          # Plummer scale radius [pc]
r0 = 30e3            # orbital radius [pc]
v_y = 190.0          # circular velocity [km/s]
w_perp = 100.0       # perpendicular velocity [km/s]
w_par = v_y          # parallel velocity = v_y (subhalo at rest in y)
w = np.sqrt(w_par**2 + w_perp**2)
alpha = 0.0
b = 0.0              # impact parameter [pc]

# --- Generate stars uniformly in phi1 ---
N_stars = 50000
phi1_range = 20.0  # degrees, total extent [-10, 10]
phi1_stars = np.random.uniform(-phi1_range/2, phi1_range/2, N_stars)

# Convert phi1 to y [pc]
y_stars = np.radians(phi1_stars) * r0

# --- Compute velocity kicks ---
denom = w * ((b**2 + r_s**2) * w**2 + w_perp**2 * y_stars**2)

Delta_vy = -2 * G * M_sub * w_perp**2 * y_stars / denom
Delta_vz = 2 * G * M_sub * (b * w**2 * np.sin(alpha) - y_stars * w_perp * w_par * np.cos(alpha)) / denom

# --- Plot ---
fig, axes = plt.subplots(1, 3, figsize=(15, 5))

# Panel 1: Delta v_y vs phi1 (scatter)
ax = axes[0]
ax.scatter(phi1_stars, Delta_vy, s=0.3, alpha=0.3, c='r', rasterized=True)
ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=13)
ax.set_ylabel(r'$\Delta v_y$ [km/s]', fontsize=13)
ax.set_title('Along-stream kick', fontsize=13)
ax.axhline(0, color='gray', ls='--', lw=0.5)

# Panel 2: Delta v_z vs phi1 (scatter)
ax = axes[1]
ax.scatter(phi1_stars, Delta_vz, s=0.3, alpha=0.3, c='g', rasterized=True)
ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=13)
ax.set_ylabel(r'$\Delta v_z$ [km/s]', fontsize=13)
ax.set_title('Perpendicular kick', fontsize=13)
ax.axhline(0, color='gray', ls='--', lw=0.5)

# Panel 3: Histograms of Delta v_y and Delta v_z
ax = axes[2]
bins = np.linspace(-0.8, 0.8, 80)
ax.hist(Delta_vy, bins=bins, alpha=0.6, color='r', label=r'$\Delta v_y$', density=True)
ax.hist(Delta_vz, bins=bins, alpha=0.6, color='g', label=r'$\Delta v_z$', density=True)
ax.set_xlabel(r'$\Delta v$ [km/s]', fontsize=13)
ax.set_ylabel('Density', fontsize=13)
ax.set_title('Velocity kick distribution', fontsize=13)
ax.legend(fontsize=11)

fig.suptitle(
    rf'$N = {N_stars}$ stars uniform in $\phi_1 \in [-10°, 10°]$;  '
    rf'$M = 10^7\,M_\odot$, $r_s = 250$ pc, $b = 0$, $w_\perp = 100$ km/s',
    fontsize=12, y=1.02
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_distribution.png',
            dpi=150, bbox_inches='tight')
plt.show()
print("Plot saved.")

# Print some stats
print(f"\n--- Stats ---")
print(f"Max |Delta v_y|: {np.max(np.abs(Delta_vy)):.4f} km/s")
print(f"Max |Delta v_z|: {np.max(np.abs(Delta_vz)):.4f} km/s")
print(f"Median |Delta v_y|: {np.median(np.abs(Delta_vy)):.4f} km/s")
print(f"Median |Delta v_z|: {np.median(np.abs(Delta_vz)):.4f} km/s")
print(f"Fraction with |Delta v_y| > 0.1 km/s: {np.mean(np.abs(Delta_vy) > 0.1):.3f}")
print(f"Fraction with |Delta v_y| > 0.01 km/s: {np.mean(np.abs(Delta_vy) > 0.01):.3f}")
