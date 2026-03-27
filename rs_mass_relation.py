"""
Plot the r_s (Plummer) vs M_halo relation from Erkal et al. (2016),
calibrated to Via Lactea II simulations.

r_s = 1.62 kpc * (M / 10^8 Msun)^0.5
"""

import numpy as np
import matplotlib.pyplot as plt

M = np.logspace(4, 10, 200)  # Msun
r_s = 1620.0 * (M / 1e8)**0.5  # pc

fig, ax = plt.subplots(figsize=(8, 6))
ax.loglog(M, r_s, 'k-', lw=2.5, label=r'Erkal+2016: $r_s = 1.62\,\mathrm{kpc}\,(M/10^8\,M_\odot)^{1/2}$')

# Mark the four masses used
masses_mark = [1e5, 1e6, 1e7, 1e8]
rs_mark = [1620.0 * (m / 1e8)**0.5 for m in masses_mark]
ax.scatter(masses_mark, rs_mark, s=120, c=['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728'],
           zorder=5, edgecolors='k', linewidths=1.2)

for m, r in zip(masses_mark, rs_mark):
    ax.annotate(f'{r:.0f} pc', xy=(m, r), xytext=(m * 2.5, r * 0.6),
                fontsize=11, ha='left',
                arrowprops=dict(arrowstyle='->', color='gray', lw=0.8))

ax.set_xlabel(r'$M_{\rm sub}$ [$M_\odot$]', fontsize=14)
ax.set_ylabel(r'$r_s$ (Plummer) [pc]', fontsize=14)
ax.set_title('CDM subhalo mass-size relation (Erkal et al. 2016)', fontsize=14)
ax.legend(fontsize=12, loc='upper left')
ax.set_xlim(1e4, 1e10)
ax.set_ylim(10, 2e4)
ax.tick_params(labelsize=12)
ax.grid(True, alpha=0.3, which='both')

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/rs_mass_relation.png',
            dpi=150, bbox_inches='tight')
plt.show()
print("Saved rs_mass_relation.png")
