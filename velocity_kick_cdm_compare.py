"""
Compare velocity kicks at full vs half relative velocity.
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

G = 4.300e-3
r0 = 20e3
alpha = 0.0
b = 0.0

def r_s_plummer(M):
    return 1620.0 * (M / 1e8)**0.5

# Two velocity cases (same direction, different magnitude)
w_perp_1 = 100.0;  w_par_1 = 190.0
w_1 = np.sqrt(w_par_1**2 + w_perp_1**2)

w_perp_2 = 50.0;   w_par_2 = 95.0
w_2 = np.sqrt(w_par_2**2 + w_perp_2**2)

masses = [1e5, 1e6, 1e7, 1e8]
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

phi1_deg = np.linspace(-40, 40, 5000)
y_pc = np.radians(phi1_deg) * r0

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
axes = axes.flatten()

for i, M in enumerate(masses):
    rs = r_s_plummer(M)
    ax = axes[i]

    # Case 1: w = 215 km/s
    denom1 = w_1 * ((b**2 + rs**2) * w_1**2 + w_perp_1**2 * y_pc**2)
    Dvy1 = -2 * G * M * w_perp_1**2 * y_pc / denom1
    peak1 = G * M * w_perp_1 / (w_1**2 * rs)
    hw1 = np.degrees(w_1 / w_perp_1 * rs / r0)

    # Case 2: w = 107 km/s
    denom2 = w_2 * ((b**2 + rs**2) * w_2**2 + w_perp_2**2 * y_pc**2)
    Dvy2 = -2 * G * M * w_perp_2**2 * y_pc / denom2
    peak2 = G * M * w_perp_2 / (w_2**2 * rs)
    hw2 = np.degrees(w_2 / w_perp_2 * rs / r0)

    ax.plot(phi1_deg, Dvy1, color=colors[i], lw=2,
            label=rf'$w = {w_1:.0f}$ km/s, peak = {peak1:.4f} km/s')
    ax.plot(phi1_deg, Dvy2, color=colors[i], lw=2, ls='--',
            label=rf'$w = {w_2:.0f}$ km/s, peak = {peak2:.4f} km/s')
    ax.axhline(0, color='gray', ls='--', lw=0.5)

    rs_deg = np.degrees(rs / r0)
    ax.set_title(
        rf'$M = 10^{int(np.log10(M))}\ M_\odot$,  $r_s = {rs_deg:.2f}°$',
        fontsize=12
    )
    ax.set_ylabel(r'$\Delta v_y$ [km/s]', fontsize=12)
    ax.legend(fontsize=9, loc='best')
    ax.set_xlim(-40, 40)
    ax.tick_params(labelsize=11)

for ax in axes[2:]:
    ax.set_xlabel(r'$\phi_1$ [deg]', fontsize=12)

fig.suptitle(
    r'Along-stream velocity kick $\Delta v_y$: full vs half relative velocity'
    '\n'
    rf'$r_0 = 20$ kpc, $b = 0$, same $w_\perp/w_\parallel$ ratio',
    fontsize=13, y=1.02
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_kick_cdm_compare.png',
            dpi=150, bbox_inches='tight')
plt.show()

# Summary
print(f"\n{'M':>10s} | {'w=215: peak [km/s]':>20s} {'hw [deg]':>10s} | {'w=107: peak [km/s]':>20s} {'hw [deg]':>10s} | ratio")
print("-" * 90)
for M in masses:
    rs = r_s_plummer(M)
    p1 = G * M * w_perp_1 / (w_1**2 * rs)
    p2 = G * M * w_perp_2 / (w_2**2 * rs)
    h1 = np.degrees(w_1 / w_perp_1 * rs / r0)
    h2 = np.degrees(w_2 / w_perp_2 * rs / r0)
    print(f"{M:10.0e} | {p1:20.5f} {h1:10.2f} | {p2:20.5f} {h2:10.2f} | {p2/p1:5.2f}x")
