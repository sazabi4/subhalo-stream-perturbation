"""
CDM subhalo mass-size relation with tidal stripping.

Pipeline:
1. Field NFW halo: concentration from Dutton & Maccio (2014)
2. Tidal stripping: Penarrubia et al. (2010) tidal tracks
3. Convert stripped NFW r_max to Plummer r_s

Compare with the Erkal+2016 relation and the values used in Erkal+2015b.
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

# --- Constants ---
G = 4.300e-3       # pc (km/s)^2 / Msun
rho_crit = 127.4   # Msun / kpc^3 at z=0 (H0=67.8)
h = 0.678          # Planck 2015


def concentration_dm14(M200):
    """Dutton & Maccio (2014) concentration-mass relation, z=0, Planck."""
    log_M_scaled = np.log10(M200 * h / 1e12)
    log_c = 0.905 - 0.101 * log_M_scaled
    return 10**log_c


def f_nfw(x):
    """NFW profile function: ln(1+x) - x/(1+x)."""
    return np.log(1 + x) - x / (1 + x)


def nfw_field_properties(M200):
    """Compute field NFW halo properties from M200."""
    c = concentration_dm14(M200)
    r200_kpc = (3 * M200 / (800 * np.pi * rho_crit))**(1./3.)
    rs_kpc = r200_kpc / c
    rmax_kpc = 2.163 * rs_kpc

    # V_max from enclosed mass at r_max
    M_rmax = M200 * f_nfw(2.163) / f_nfw(c)
    rmax_pc = rmax_kpc * 1e3
    Vmax = np.sqrt(G * M_rmax / rmax_pc)  # km/s

    return c, r200_kpc, rs_kpc, rmax_kpc, Vmax


def tidal_track(f_b):
    """
    Penarrubia tidal track for NFW (cuspy) subhalos.
    f_b = M_bound / M_infall.
    From arXiv:2403.09597, Table 1, NFW coefficients.
    Returns (Vmax/Vmax0, rmax/rmax0).
    """
    mu_V, eta_V = 0.618, 0.290
    mu_R, eta_R = 0.553, 0.468
    Vmax_ratio = 2**mu_V * f_b**eta_V / (1 + f_b)**mu_V
    rmax_ratio = 2**mu_R * f_b**eta_R / (1 + f_b)**mu_R
    return Vmax_ratio, rmax_ratio


def stripped_subhalo(M_bound, f_b=0.03):
    """
    Compute stripped subhalo properties.
    M_bound: present-day bound mass [Msun]
    f_b: bound mass fraction (M_bound / M_infall)
    """
    M_infall = M_bound / f_b

    # Field halo properties at infall
    c_inf, r200_inf, rs_inf, rmax_inf, Vmax_inf = nfw_field_properties(M_infall)

    # Apply tidal track
    Vmax_ratio, rmax_ratio = tidal_track(f_b)
    rmax_stripped = rmax_inf * rmax_ratio  # kpc
    Vmax_stripped = Vmax_inf * Vmax_ratio  # km/s
    rs_stripped = rmax_stripped / 2.163     # kpc

    return {
        'M_bound': M_bound,
        'M_infall': M_infall,
        'f_b': f_b,
        'c_infall': c_inf,
        'rmax_infall_kpc': rmax_inf,
        'Vmax_infall': Vmax_inf,
        'rmax_stripped_kpc': rmax_stripped,
        'rs_NFW_stripped_kpc': rs_stripped,
        'Vmax_stripped': Vmax_stripped,
    }


# --- Compute for a range of bound masses ---
M_bound_arr = np.logspace(5, 9, 100)

# Different f_b values
fb_values = [0.01, 0.03, 0.1]
fb_labels = ['$f_b = 0.01$ (99% stripped)', '$f_b = 0.03$ (97% stripped)',
             '$f_b = 0.1$ (90% stripped)']
fb_colors = ['#d62728', '#2ca02c', '#1f77b4']

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# --- Left panel: r_s (Plummer equivalent) vs M_bound ---
ax = axes[0]

for fb, label, color in zip(fb_values, fb_labels, fb_colors):
    rs_stripped = []
    for M in M_bound_arr:
        result = stripped_subhalo(M, f_b=fb)
        # Plummer equivalent: r_s_Plummer ~ r_s_NFW_stripped
        rs_stripped.append(result['rs_NFW_stripped_kpc'] * 1e3)  # pc
    ax.loglog(M_bound_arr, rs_stripped, color=color, lw=2, label=label)

# Field halo (no stripping) for reference
rs_field = []
for M in M_bound_arr:
    _, _, rs_kpc, _, _ = nfw_field_properties(M)
    rs_field.append(rs_kpc * 1e3)  # pc
ax.loglog(M_bound_arr, rs_field, 'k--', lw=1.5, label='Field halo $r_s^{\\rm NFW}$')

# Erkal+2016 relation
rs_erkal = 1620 * (M_bound_arr / 1e8)**0.5
ax.loglog(M_bound_arr, rs_erkal, 'k:', lw=1.5, label='Erkal+2016 Plummer')

# Mark the four key masses
for M_mark in [1e5, 1e6, 1e7, 1e8]:
    result = stripped_subhalo(M_mark, f_b=0.03)
    rs_pc = result['rs_NFW_stripped_kpc'] * 1e3
    ax.plot(M_mark, rs_pc, 'o', color='#2ca02c', ms=8, zorder=5)
    ax.annotate(f'{rs_pc:.0f} pc', xy=(M_mark, rs_pc),
                xytext=(M_mark * 2, rs_pc * 0.5), fontsize=9,
                arrowprops=dict(arrowstyle='->', color='gray', lw=0.8))

# Erkal+2015b paper values
erkal_M = [1e7, 10**7.5, 1e8]
erkal_rs = [250, 395, 625]
ax.scatter(erkal_M, erkal_rs, marker='*', s=200, c='purple', zorder=6,
           label='Erkal+2015b values')

ax.set_xlabel(r'$M_{\rm bound}$ [$M_\odot$]', fontsize=13)
ax.set_ylabel(r'$r_s$ [pc]', fontsize=13)
ax.set_title('Scale radius vs bound mass', fontsize=13)
ax.legend(fontsize=9, loc='upper left')
ax.set_xlim(1e5, 1e9)
ax.set_ylim(1, 5e3)
ax.grid(True, alpha=0.3, which='both')
ax.tick_params(labelsize=11)

# --- Right panel: V_max vs M_bound ---
ax = axes[1]

for fb, label, color in zip(fb_values, fb_labels, fb_colors):
    Vmax_arr = []
    for M in M_bound_arr:
        result = stripped_subhalo(M, f_b=fb)
        Vmax_arr.append(result['Vmax_stripped'])
    ax.loglog(M_bound_arr, Vmax_arr, color=color, lw=2, label=label)

# Field halo V_max
Vmax_field = []
for M in M_bound_arr:
    _, _, _, _, Vm = nfw_field_properties(M)
    Vmax_field.append(Vm)
ax.loglog(M_bound_arr, Vmax_field, 'k--', lw=1.5, label='Field halo $V_{\\rm max}$')

ax.set_xlabel(r'$M_{\rm bound}$ [$M_\odot$]', fontsize=13)
ax.set_ylabel(r'$V_{\rm max}$ [km/s]', fontsize=13)
ax.set_title(r'$V_{\rm max}$ vs bound mass', fontsize=13)
ax.legend(fontsize=9, loc='upper left')
ax.set_xlim(1e5, 1e9)
ax.grid(True, alpha=0.3, which='both')
ax.tick_params(labelsize=11)

fig.suptitle('CDM subhalo properties: field halo + tidal stripping (Penarrubia track)',
             fontsize=14, y=1.02)
plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/subhalo_mass_size.png',
            dpi=150, bbox_inches='tight')
print("Saved subhalo_mass_size.png")

# --- Print summary table ---
print(f"\n{'M_bound':>10s} {'M_infall':>10s} {'c_inf':>6s} {'rmax_inf':>10s} "
      f"{'rmax_strip':>10s} {'rs_strip':>10s} {'Vmax_strip':>10s} {'rs_Erkal':>10s}")
print(f"{'[Msun]':>10s} {'[Msun]':>10s} {'':>6s} {'[pc]':>10s} "
      f"{'[pc]':>10s} {'[pc]':>10s} {'[km/s]':>10s} {'[pc]':>10s}")
print("-" * 90)
for M in [1e5, 1e6, 1e7, 1e8]:
    result = stripped_subhalo(M, f_b=0.03)
    rs_erkal = 1620 * (M / 1e8)**0.5
    print(f"{M:10.0e} {result['M_infall']:10.0e} {result['c_infall']:6.1f} "
          f"{result['rmax_infall_kpc']*1e3:10.1f} "
          f"{result['rmax_stripped_kpc']*1e3:10.1f} "
          f"{result['rs_NFW_stripped_kpc']*1e3:10.1f} "
          f"{result['Vmax_stripped']:10.2f} "
          f"{rs_erkal:10.0f}")
