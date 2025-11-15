import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
import os

"""
This program plots:
- Single particle simulation using RK4 to compare analytical z(t) to numerical z(t)
- Single particle simulation using RK4 and FE for different n-values: plot relative error between analytical and numerical
"""

# File setup
dir_path = os.path.dirname(os.path.realpath(__file__))
os.chdir(dir_path)
fig_dir = os.path.join(dir_path, "../figures")
os.makedirs(fig_dir, exist_ok=True)

# Global plot settings
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 14,
    'figure.figsize': (6,4),
    'axes.titlesize': 16,
    'axes.labelsize': 14,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'lines.linewidth': 1.2,
    'figure.dpi': 150,
})

# Helper function to add legend below plot
def add_legend_below(ncol=2):
    legend = plt.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.25),
        ncol=ncol,
        frameon=True
    )
    plt.tight_layout(rect=[0, 0.05, 1, 1])

# Parameters
q = 1.0       # [e]
m = 40.078    # [u] (Ca+)
V0 = 2.41e6   # [u*(μm)^2/(μs)^2*e]
B0 = 9.65e1   # [u/(μs·e)]
d  = 500.0    # [μm]
z0 = 20       # [μm]
t_end = 50    # [µs]

# ---------------- Single particle z(t) (RK4) -----------------------
# simulation data
pos_RK4 = np.loadtxt("../output/single_particle_pos_RK4.txt", skiprows=1, unpack=True)
pos_FE = np.loadtxt("../output/single_particle_pos_FE.txt", skiprows=1, unpack=True)
t_RK4, _, _, z_RK4 = pos_RK4
t_FE, _, _, z_FE = pos_FE

# compute numerical frequency
peaks_idx, _ = find_peaks(z_RK4)
periods = np.diff(t_RK4[peaks_idx])     # time between consecutive peaks
T_mean = np.mean(periods)               # mean period
omega_z_num = 2 * np.pi / T_mean        # frequency

print("----- Numerical results -----")
print(f"Mean period T = {T_mean:.4f} μs")
print(f"Numerical ω_z = {omega_z_num:.4f} 1/μs")

# Analytical solution
omega_z = np.sqrt(2 * q * V0 / (m * d**2))
z_analytic = z0 * np.cos(omega_z * t_RK4)
T_analytic = 2*np.pi / omega_z

print("----- Analytical results -----")
print(f"Analytical frequency ω_z = {omega_z:.4f} 1/µs")
print(f"Period T = {T_analytic:.4f} μs")
print(f"Expected number of oscillations: {t_end/T_analytic:.1f}")

# Plot z(t) numerical vs analytical
plt.figure()
plt.plot(t_FE, z_FE, label="FE")
plt.plot(t_RK4, z_analytic, linestyle="--", label="Analytical", color="blue")
plt.plot(t_RK4, z_RK4, label="RK4", color="mediumvioletred")
plt.xlabel(r"$t$ [µs]")
plt.ylabel(r"$z(t)$ [µm]")
plt.grid(True)
add_legend_below(ncol=2)
plt.savefig(os.path.join(fig_dir, "z_single_particle.pdf"), bbox_inches='tight', facecolor='white')
plt.show()


# ---------------- Single-particle with different n -----------------------

nvals = [4000, 8000, 16000, 32000]
methods = ["RK4", "FE"]

for method in methods:
    plt.figure()
    for n in nvals:
        # numerical results
        t, x, y, z = np.loadtxt(f"../output/single_particle_{method}_pos_n{n}.txt", skiprows=1, unpack=True)

        # analytical results
        t_ana, x_ana, y_ana, z_ana = np.loadtxt(f"../output/analytical_solution_single_n{n}.txt", skiprows=1, unpack=True)
        r_exact = np.vstack((x_ana[:-1], y_ana[:-1], z_ana[:-1]))
        r_num = np.vstack((x, y, z))
        R = np.linalg.norm(r_exact, axis=0)
        rel_err = np.zeros_like(R)
        mask = R != 0
        rel_err[mask] = np.linalg.norm(r_exact - r_num, axis=0)[mask] / R[mask]

        plt.plot(t[1:-1], rel_err[1:-1], label=f"n = {n}", lw=1.5)

    plt.yscale("log")
    plt.xlabel(r"Time [µs]")
    plt.ylabel(r"Relative error $\epsilon(t)$")
    plt.grid(True, alpha=0.7)
    add_legend_below(ncol=2)
    plt.savefig(os.path.join(fig_dir, f"error_{method}.pdf"), bbox_inches='tight', facecolor='white')
    plt.show()

