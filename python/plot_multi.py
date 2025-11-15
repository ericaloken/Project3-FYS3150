import numpy as np
import matplotlib.pyplot as plt
import os

"""
This program plots:
- Particles remaining inside the trap for different frequencies 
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
    'figure.figsize': (6, 4),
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
        bbox_to_anchor=(0.5, -0.15),
        ncol=ncol,
        frameon=True
    )
    plt.tight_layout(rect=[0, 0.05, 1, 1])

total_particles = 100           # number of particles in the beginning of each simulation


# ----------- Plotting ---------------
plt.figure(figsize=(6, 6))

# extracting data and plotting
omega_V, particles = np.loadtxt("../output/particle_vs_omega_f0.1.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, ".-", label = "f = 0.1")
omega_V, particles = np.loadtxt("../output/particle_vs_omega_f0.4.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, ".-", label = "f = 0.4")
omega_V, particles = np.loadtxt("../output/particle_vs_omega_f0.7.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, ".-", label = "f = 0.7")


# Analytical resonances
plt.axvline(1.387, color = "r", label = r"$2 \cdot \omega_z$", linestyle="--")
plt.axvline(2.199, color = "r", label = r"$\omega_+ - \omega_-$", linestyle="-.")
plt.xlabel(r"Frequency $\omega_V$ [MHz]")
plt.ylabel(r"Fraction of Trapped Particles")
add_legend_below(ncol=2)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "frac_Particles_remaining.pdf"), bbox_inches='tight', facecolor='white')
plt.show()


# ----------- Zoomed Plotting ---------------
plt.figure(figsize=(6,6))

# extracting data and plotting
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.1.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C0-", label = f"f=0.1, no inter.")
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.1_interactions.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C0--", label = "f=0.1, w/ inter.")
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.4.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C1-", label = "f=0.4, no inter.")
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.4_interactions.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C1--", label = "f=0.4, w/ inter.")
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.7.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C2-", label = "f=0.7, no inter.")
omega_V, particles = np.loadtxt("../output/zoomed_particle_vs_omega_f0.7_interactions.txt", unpack = True)
plt.plot(omega_V, particles/total_particles, "C2--", label = "f=0.7, w/ inter.")

plt.xlabel(r"Frequency $\omega_V$ [MHz]")
plt.ylabel(r"Fraction of Trapped Particles")
plt.legend(frameon=True, loc='lower left')
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "frac_Particles_remaining_zoomed.pdf"), bbox_inches='tight', facecolor='white')
plt.show()