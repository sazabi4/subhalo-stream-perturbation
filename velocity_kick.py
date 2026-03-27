"""
Velocity kick on stream stars from a subhalo flyby,
following Erkal & Belokurov (2015), Equations 1-3.

Setup: stream on circular orbit, subhalo flies through perpendicular
to the orbital plane (alpha=0, direct impact b along x-axis).
"""

import numpy as np
import matplotlib.pyplot as plt

# --- Physical constants ---
G = 4.300e-3  # gravitational constant in pc (km/s)^2 / Msun

# --- Fiducial parameters (matching paper Section 4.1) ---
M_sub = 1e7        # subhalo mass [Msun]
r_s = 250.0         # Plummer scale radius [pc]
r0 = 30e3           # orbital radius [pc] (30 kpc)
v_y = 190.0         # circular velocity [km/s]

# Impact geometry: perpendicular to orbital plane
w_perp = 100.0      # perpendicular velocity [km/s]
w_par = 0.0         # parallel velocity component [km/s]
w = np.sqrt(w_perp**2 + w_par**2)  # total relative velocity
alpha = 0.0         # impact angle (direct impact)
b_x = 0.0           # impact parameter x-component [pc]
b_z = 0.0           # impact parameter z-component [pc]
b = np.sqrt(b_x**2 + b_z**2)  # total impact parameter [pc]

# --- Compute velocity kicks along the stream ---
# y is the position along the stream relative to the impact point [pc]
# Convert to angular position phi1 [degrees]: phi1 = y / r0 * (180/pi)

y_pc = np.linspace(-5000, 5000, 2000)  # position along stream [pc]
phi1 = np.degrees(y_pc / r0)           # angular position [degrees]

# Denominators from Eqs 1-3
# For perpendicular impact (w_par = 0, alpha = 0):
#   w_parallel component along stream: w_|| = v_y - w_y = v_y (since w_y=0 for perp. impact)
#   But following the paper's convention more carefully:
#   The subhalo moves in z-direction with velocity w_z = w_perp
#   w_x = -w_perp * sin(alpha) = 0, w_y = 0, w_z = w_perp * cos(alpha) = w_perp
#   w_|| = v_y - w_y = v_y
#   w_perp = sqrt(w_x^2 + w_z^2) = w_perp (as defined)

# The velocity kick formulae (Eqs 1-3):
# Common denominator factor
denom = w * ((b**2 + r_s**2) * w**2 + w_perp**2 * y_pc**2)

# Eq 1: Delta v_x (kick along x, radial direction from host)
# Delta v_x = 2GM (b w^2 cos(alpha) + y w_perp w_|| sin(alpha)) / denom
# For alpha=0, b=0: Delta v_x = 0
Delta_vx = 2 * G * M_sub * (b * w**2 * np.cos(alpha) + y_pc * w_perp * w_par * np.sin(alpha)) / denom

# Eq 2: Delta v_y (kick along stream direction)
# Delta v_y = -2GM w_perp^2 y / denom
Delta_vy = -2 * G * M_sub * w_perp**2 * y_pc / denom

# Eq 3: Delta v_z (kick perpendicular to orbital plane)
# Delta v_z = 2GM (b w^2 sin(alpha) - y w_perp w_|| cos(alpha)) / denom
# For alpha=0, w_||=v_y: Delta v_z = -2GM y w_perp v_y / denom
# But wait - for the perpendicular impact case, w_|| = v_y - w_y.
# With w_y = 0, w_|| = v_y. But w_|| enters the formula differently.
# Let me re-read: w_|| = v_y - w_y, and the total w = sqrt(w_||^2 + w_perp^2)
Delta_vz = 2 * G * M_sub * (b * w**2 * np.sin(alpha) - y_pc * w_perp * w_par * np.cos(alpha)) / denom

# --- Also compute for the general case with w_|| = v_y ---
# In the paper's setup, w_|| = v_y - w_y. For the fiducial case,
# the subhalo moves at w_z = 100 km/s perp to the orbital plane,
# so w_y = 0 and w_|| = v_y = 190 km/s.
# Let's recompute with the full w including w_||:
w_par_full = v_y  # w_|| = v_y for subhalo at rest in y-direction
w_full = np.sqrt(w_par_full**2 + w_perp**2)

denom_full = w_full * ((b**2 + r_s**2) * w_full**2 + w_perp**2 * y_pc**2)

Delta_vx_full = 2 * G * M_sub * (b * w_full**2 * np.cos(alpha) + y_pc * w_perp * w_par_full * np.sin(alpha)) / denom_full
Delta_vy_full = -2 * G * M_sub * w_perp**2 * y_pc / denom_full
Delta_vz_full = 2 * G * M_sub * (b * w_full**2 * np.sin(alpha) - y_pc * w_perp * w_par_full * np.cos(alpha)) / denom_full

# --- Plotting ---
fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

# Characteristic scales for annotation
# Half-width of the kick: y_hw ~ w/w_perp * sqrt(b^2 + r_s^2)
y_hw = w_full / w_perp * np.sqrt(b**2 + r_s**2)
phi_hw = np.degrees(y_hw / r0)

# Max kick amplitude: GM w_perp / (w^2 sqrt(b^2 + r_s^2))
# For Delta_vy, the max occurs at y ~ y_hw, with amplitude ~ GM/(w * sqrt(b^2+r_s^2))
Delta_vy_max = G * M_sub * w_perp / (w_full**2 * np.sqrt(b**2 + r_s**2))

ax = axes[0]
ax.plot(phi1, Delta_vx_full, 'b-', lw=2)
ax.axhline(0, color='gray', ls='--', lw=0.5)
ax.set_ylabel(r'$\Delta v_x$ [km/s]', fontsize=13)
ax.set_title(
    rf'Velocity kick from subhalo flyby: $M = 10^{{{int(np.log10(M_sub))}}}\ M_\odot$, '
    rf'$r_s = {r_s:.0f}$ pc, $w_\perp = {w_perp:.0f}$ km/s, $b = {b:.0f}$ pc',
    fontsize=12
)
ax.tick_params(labelsize=11)

ax = axes[1]
ax.plot(phi1, Delta_vy_full, 'r-', lw=2)
ax.axhline(0, color='gray', ls='--', lw=0.5)
ax.set_ylabel(r'$\Delta v_y$ [km/s]', fontsize=13)
# Mark the half-width
ax.axvline(phi_hw, color='gray', ls=':', lw=1, alpha=0.7)
ax.axvline(-phi_hw, color='gray', ls=':', lw=1, alpha=0.7)
ax.annotate(
    rf'$\sim {3.5*phi_hw:.2f}°$ half-width',
    xy=(phi_hw, 0), xytext=(phi_hw + 0.02, Delta_vy_full.min() * 0.5),
    fontsize=10, color='gray',
    arrowprops=dict(arrowstyle='->', color='gray')
)
ax.tick_params(labelsize=11)

ax = axes[2]
ax.plot(phi1, Delta_vz_full, 'g-', lw=2)
ax.axhline(0, color='gray', ls='--', lw=0.5)
ax.set_ylabel(r'$\Delta v_z$ [km/s]', fontsize=13)
ax.set_xlabel(r'$\phi_1$ [degrees]', fontsize=13)
ax.tick_params(labelsize=11)

for ax in axes:
    ax.set_xlim(phi1.min(), phi1.max())

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_kick_profile.png', dpi=150, bbox_inches='tight')
plt.show()
print("Plot saved to velocity_kick_profile.png")

# Print key diagnostics
print(f"\n--- Kick diagnostics ---")
print(f"w_|| = v_y = {w_par_full:.1f} km/s")
print(f"w_perp = {w_perp:.1f} km/s")
print(f"w_total = {w_full:.1f} km/s")
print(f"Half-width in y: {y_hw:.1f} pc = {phi_hw:.4f} deg")
print(f"Max |Delta v_y|: {np.max(np.abs(Delta_vy_full)):.4f} km/s")
print(f"Max |Delta v_z|: {np.max(np.abs(Delta_vz_full)):.4f} km/s")
print(f"GM/w*sqrt(b^2+r_s^2) = {G*M_sub/(w_full*np.sqrt(b**2+r_s**2)):.4f} km/s (characteristic kick scale)")
