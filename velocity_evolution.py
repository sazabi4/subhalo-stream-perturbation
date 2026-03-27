"""
Evolve stream after subhalo impact using Erkal & Belokurov (2015).

Key idea: the velocity kick is permanent, but stars MOVE to new positions.
- Position mapping: psi(psi0, t) = psi0 + (f*psi0 - g)/(psi0^2 + B^2)
- Each star retains its kick velocity Dv_y(psi0), but is now at position psi(psi0,t)
- At late times, stars from different psi0 overlap -> velocity dispersion increases

Shows a single M=10^7 impact evolving over time.
"""

import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt

# --- Constants ---
G = 4.300e-3       # pc (km/s)^2 / Msun
pc_per_kms_to_Myr = 0.9778  # 1 pc/(km/s) = 0.978 Myr

# --- Stream parameters ---
r0 = 20e3          # pc
v_y = 190.0        # km/s
sigma_vy = 1.0     # km/s

# --- Subhalo ---
M_sub = 1e7
# NFW + tidal stripped r_s
rho_crit = 127.4; h = 0.678
def rs_stripped_nfw(M_bound, f_b=0.03):
    M_infall = M_bound / f_b
    c = 10**(0.905 - 0.101 * np.log10(M_infall * h / 1e12))
    r200_kpc = (3 * M_infall / (800 * np.pi * rho_crit))**(1./3.)
    rmax_kpc = 2.163 * r200_kpc / c
    mu_R, eta_R = 0.553, 0.468
    rmax_ratio = 2**mu_R * f_b**eta_R / (1 + f_b)**mu_R
    return rmax_kpc * rmax_ratio / 2.163 * 1e3

r_s = rs_stripped_nfw(M_sub)

# --- Impact geometry ---
w_perp = 100.0
w_par = v_y
w = np.sqrt(w_par**2 + w_perp**2)
b = 0.0
alpha = 0.0

# --- EB15 parameters ---
gamma2 = 2.0  # NFW
gamma = np.sqrt(gamma2)

B2 = (b**2 + r_s**2) / r0**2 * w**2 / w_perp**2
B = np.sqrt(B2)

# tau = r0^2 / (2GM) in pc/(km/s), then convert to Myr
tau_natural = r0**2 / (2 * G * M_sub)  # pc/(km/s)
tau_Myr = tau_natural * pc_per_kms_to_Myr

t_orbital_Myr = r0 / (v_y * gamma) * pc_per_kms_to_Myr
t_caustic_Myr = 4 * gamma2 / (4 - gamma2) * w**3 * (b**2 + r_s**2) / (w_perp**2 * G * M_sub) * pc_per_kms_to_Myr

print(f"--- Parameters ---")
print(f"r_s = {r_s:.1f} pc, B = {np.degrees(B):.3f} deg")
print(f"tau = {tau_Myr:.0f} Myr")
print(f"t_orbital = {t_orbital_Myr:.0f} Myr")
print(f"t_caustic = {t_caustic_Myr:.0f} Myr")

# --- f function (Eq 17, with correct gamma*v_y*t/r0 argument) ---
def f_func(t_Myr):
    t_nat = t_Myr / pc_per_kms_to_Myr  # back to pc/(km/s)
    theta = gamma * v_y * t_nat / r0    # gamma * v_y * t / r0
    f = (4 - gamma2) / gamma2 * t_nat / tau_natural \
        - 4 * np.sin(theta) / (gamma**3) * r0 / (v_y * tau_natural)
    return f

# --- Position mapping (Eq 16) ---
def psi_map(psi0, t_Myr):
    f = f_func(t_Myr)
    return psi0 + f * psi0 / (psi0**2 + B2)  # g=0 for b=0, alpha=0

# --- Velocity kick at t=0 (Eq 2) ---
def delta_vy(psi0):
    y = psi0 * r0
    denom = w * ((b**2 + r_s**2) * w**2 + w_perp**2 * y**2)
    return -2 * G * M_sub * w_perp**2 * y / denom

# --- Density from Jacobian ---
def density_ratio(psi0, t_Myr):
    f = f_func(t_Myr)
    dpsi_dpsi0 = 1 + f * (psi0**2 + B2 - 2 * psi0**2) / (psi0**2 + B2)**2
    # = 1 + f * (B2 - psi0^2) / (psi0^2 + B2)^2
    return np.abs(1.0 / dpsi_dpsi0)

# --- Generate stars ---
N_stars = 30000
np.random.seed(42)
psi0_stars = np.random.uniform(-0.15, 0.15, N_stars)  # ~[-8.6, 8.6] deg
vy_intrinsic = np.random.normal(0, sigma_vy, N_stars)

# Each star's kick (permanent)
kick_stars = delta_vy(psi0_stars)

# --- Time snapshots ---
times_Myr = [0, 50, 200, 500, 1500, 3000]

fig, axes = plt.subplots(len(times_Myr), 2, figsize=(14, 4 * len(times_Myr)))

for k, t in enumerate(times_Myr):
    # Position at time t
    if t == 0:
        psi_now = psi0_stars.copy()
    else:
        psi_now = psi_map(psi0_stars, t)

    phi1_now = np.degrees(psi_now)

    # Velocity: intrinsic + kick (kick is permanent, attached to each star)
    vy_total = vy_intrinsic + kick_stars

    # Density on a grid
    psi0_grid = np.linspace(-0.15, 0.15, 10000)
    if t == 0:
        psi_grid = psi0_grid.copy()
    else:
        psi_grid = psi_map(psi0_grid, t)
    rho = density_ratio(psi0_grid, t)
    phi1_grid = np.degrees(psi_grid)

    # --- Left: v_y vs phi1 ---
    ax = axes[k, 0]
    ax.scatter(phi1_now, vy_total, s=0.5, alpha=0.3, c='#2ca02c', rasterized=True)
    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.set_ylabel(r'$v_y - \langle v_y \rangle$ [km/s]', fontsize=11)
    ax.set_xlim(-8, 8)
    ax.set_ylim(-3, 3)

    # Compute local velocity dispersion in a window
    phase_label = ''
    if t < t_orbital_Myr:
        phase_label = '(compression)'
    elif t < t_caustic_Myr:
        phase_label = '(expansion)'
    else:
        phase_label = '(caustic)'
    ax.set_title(rf'$t = {t}$ Myr {phase_label}', fontsize=12)

    # --- Right: density ---
    ax = axes[k, 1]
    rho_clipped = np.clip(rho, 0, 8)
    ax.plot(phi1_grid, rho_clipped, '#2ca02c', lw=1)
    ax.axhline(1, color='gray', ls='--', lw=0.5)
    ax.set_ylabel(r'$\rho / \rho_0$', fontsize=11)
    ax.set_xlim(-8, 8)
    ax.set_ylim(0, 5)
    ax.set_title(rf'$t = {t}$ Myr', fontsize=12)

axes[-1, 0].set_xlabel(r'$\phi_1$ [deg]', fontsize=12)
axes[-1, 1].set_xlabel(r'$\phi_1$ [deg]', fontsize=12)

fig.suptitle(
    rf'Stream evolution after impact: $M = 10^7\ M_\odot$, $r_s = {r_s:.0f}$ pc'
    '\n'
    rf'$r_0 = 20$ kpc, $w = {w:.0f}$ km/s, '
    rf'$t_{{\rm orbital}} = {t_orbital_Myr:.0f}$ Myr, $t_{{\rm caustic}} = {t_caustic_Myr:.0f}$ Myr, '
    rf'$\sigma_{{v_y}} = {sigma_vy}$ km/s',
    fontsize=12, y=1.01
)

plt.tight_layout()
plt.savefig('/Users/tingli/Dropbox/claude_research/spec-s5-stream/velocity_evolution.png',
            dpi=150, bbox_inches='tight')
print("\nSaved velocity_evolution.png")

# Measure velocity dispersion in the gap region vs outside
print(f"\n{'t [Myr]':>10s} {'sigma_all':>10s} {'sigma(|phi1|<2)':>16s} {'sigma(|phi1|>4)':>16s}")
print("-" * 55)
for t in times_Myr:
    if t == 0:
        psi_now = psi0_stars
    else:
        psi_now = psi_map(psi0_stars, t)
    phi1 = np.degrees(psi_now)
    vy = vy_intrinsic + kick_stars

    sig_all = np.std(vy)
    mask_gap = np.abs(phi1) < 2
    mask_out = np.abs(phi1) > 4
    sig_gap = np.std(vy[mask_gap]) if np.sum(mask_gap) > 10 else np.nan
    sig_out = np.std(vy[mask_out]) if np.sum(mask_out) > 10 else np.nan
    print(f"{t:10d} {sig_all:10.4f} {sig_gap:16.4f} {sig_out:16.4f}")
