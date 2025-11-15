import numpy as np
import matplotlib.pyplot as plt
import os

"""
This program plots:
- Two-particle simulation without interaction using RK4: (x,y), (x,vx), (z,vz)
- Two-particle simulation with interaction using RK4: (x,y), (x,vx), (z,vz)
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

marker_size = 50

# Parameters
q = 1.0       # [e]
m = 40.078    # [u] (Ca+)
V0 = 2.41e6   # [u*(μm)^2/(μs)^2*e]
B0 = 9.65e1   # [u/(μs·e)]
d  = 500.0    # [μm]
z0 = 20       # [μm]
t_end = 50    # [µs]

# ---------------- WITHOUT INTERACTION (RK4) -----------------------
pos2 = np.loadtxt("../output/two_particle_pos.txt", skiprows=1, unpack=True)
vel2 = np.loadtxt("../output/two_particle_vel.txt", skiprows=1, unpack=True)
t, x1, y1, z1, x2, y2, z2 = pos2
t, vx1, vy1, vz1, vx2, vy2, vz2 = vel2

# (x, y) plane
plt.figure(figsize=(6, 6))
plt.plot(x1, y1, label="Particle 1", color="blue")
plt.plot(x2, y2, label="Particle 2", color="mediumvioletred")
plt.scatter(x1[0], y1[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(x2[0], y2[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(x1[-1], y1[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(x2[-1], y2[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$x(t)$ [µm]")
plt.ylabel(r"$y(t)$ [µm]")
plt.gca().set_aspect("equal", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "xy_two_particles.pdf"), bbox_inches='tight', facecolor='white')
plt.show()

# (x, vx) plane
plt.figure(figsize=(6,6))
plt.plot(x1, vx1, label="Particle 1", color="blue")
plt.plot(x2, vx2, label="Particle 2", color="mediumvioletred")
plt.scatter(x1[0], vx1[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(x2[0], vx2[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(x1[-1], vx1[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(x2[-1], vx2[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$x(t)$ [µm]")
plt.ylabel(r"$v_x(t)$ [µm/µs]")
plt.gca().set_aspect("equal", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "xvx_two_particles.pdf"), bbox_inches='tight', facecolor='white')
plt.show()

# (z, vz) plane
plt.figure(figsize=(6,6))
plt.plot(z1, vz1, label="Particle 1", color="blue")
plt.plot(z2, vz2, label="Particle 2", color="mediumvioletred")
plt.scatter(z1[0], vz1[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(z2[0], vz2[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(z1[-1], vz1[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(z2[-1], vz2[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$z(t)$ [µm]")
plt.ylabel(r"$v_z(t)$ [µm/µs]")
plt.gca().set_aspect("auto", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "zvz_two_particles.pdf"), bbox_inches='tight', facecolor='white')
plt.show()

# ---------------- WITH INTERACTION (RK4) -----------------------
pos3 = np.loadtxt("../output/two_particle_interaction_pos.txt", skiprows=1, unpack=True)
vel3 = np.loadtxt("../output/two_particle_interaction_vel.txt", skiprows=1, unpack=True)
t, x1_int, y1_int, z1_int, x2_int, y2_int, z2_int = pos3
t, vx1_int, vy1_int, vz1_int, vx2_int, vy2_int, vz2_int = vel3

# (x, y) plane
plt.figure(figsize=(6,6))
plt.plot(x1_int, y1_int, label="Particle 1", color="blue")
plt.plot(x2_int, y2_int, label="Particle 2", color="mediumvioletred")
plt.scatter(x1_int[0], y1_int[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(x2_int[0], y2_int[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(x1_int[-1], y1_int[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(x2_int[-1], y2_int[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$x(t)$ [µm]")
plt.ylabel(r"$y(t)$ [µm]")
plt.gca().set_aspect("equal", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "xy_two_particles_interaction.pdf"), bbox_inches='tight', facecolor='white')
plt.show()

# (x, vx) plane
plt.figure(figsize=(6,6))
plt.plot(x1_int, vx1_int, label="Particle 1", color="blue")
plt.plot(x2_int, vx2_int, label="Particle 2", color="mediumvioletred")
plt.scatter(x1_int[0], vx1_int[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(x2_int[0], vx2_int[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(x1_int[-1], vx1_int[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(x2_int[-1], vx2_int[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$x(t)$ [µm]")
plt.ylabel(r"$v_x(t)$ [µm/µs]")
plt.gca().set_aspect("equal", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "xvx_two_particles_interaction.pdf"), bbox_inches='tight', facecolor='white')
plt.show()

# (z, vz) plane
plt.figure(figsize=(6,6))
plt.plot(z1_int, vz1_int, label="Particle 1", color="blue")
plt.plot(z2_int, vz2_int, label="Particle 2", color="mediumvioletred")
plt.scatter(z1_int[0], vz1_int[0], color="blue", marker="o", edgecolor="black", s=marker_size, label="Initial particle 1")
plt.scatter(z2_int[0], vz2_int[0], color="mediumvioletred", marker="o", edgecolor="black", s=marker_size, label="Initial particle 2")
plt.scatter(z1_int[-1], vz1_int[-1], color="blue", marker="X", edgecolor="black", s=marker_size, label="End particle 1")
plt.scatter(z2_int[-1], vz2_int[-1], color="mediumvioletred", marker="X", edgecolor="black", s=marker_size, label="End particle 2")
plt.xlabel(r"$z(t)$ [µm]")
plt.ylabel(r"$v_z(t)$ [µm/µs]")
plt.gca().set_aspect("auto", adjustable="box")
add_legend_below(ncol=3)
plt.grid(True)
plt.savefig(os.path.join(fig_dir, "zvz_two_particles_interaction.pdf"), bbox_inches='tight', facecolor='white')
plt.show()
