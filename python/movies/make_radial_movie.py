import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation

D = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output-66"
JM, KM = 181, 361
L_atm = 20000.0
a0 = 330.0
dt = 0.001
sec_per_step = dt * L_atm / a0
steps = list(range(20, 501, 20))
I_RADIAL = 1
height_km = I_RADIAL * (L_atm / 40) / 1000.0   # level of this slice

def load(step, field):
    f = open(f"{D}/[66Ma_Golonka.xyz]_Yuc_radial_{I_RADIAL}_{step}.vtk").read().splitlines()
    for idx, l in enumerate(f):
        if l.startswith("SCALARS " + field + " "):
            data = [float(x) for x in f[idx+2:idx+2+JM*KM]]
            return np.array(data).reshape(JM, KM)   # [j][k]
    raise KeyError(field)

xi = np.arange(KM)   # longitude index
yi = np.arange(JM)   # latitude index (0 = 90N)

allu = np.concatenate([np.abs(load(s, "u")).ravel() for s in steps])
vmax = np.percentile(allu, 97) or 1.0

fig, ax = plt.subplots(figsize=(11, 5.6))

def draw(step):
    ax.clear()
    u = load(step, "u")   # vertical velocity, m/s (out of this horizontal plane)
    v = load(step, "v")   # meridional velocity, m/s
    w = load(step, "w")   # zonal velocity, m/s
    spd = np.hypot(v, w)
    pcm = ax.pcolormesh(xi, yi, u, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    # horizontal streamlines: w along x (longitude), v along y (latitude index)
    ax.streamplot(xi, yi, w, v, color="k", density=1.6, linewidth=0.5, arrowsize=0.6)
    lonticks = np.linspace(0, KM-1, 7)
    ax.set_xticks(lonticks)
    ax.set_xticklabels([f"{t*360/(KM-1):.0f}" for t in lonticks])
    latticks = [0, 45, 90, 135, 180]
    ax.set_yticks(latticks)
    ax.set_yticklabels([f"{int(90 - t*180/(JM-1))}" for t in latticks])
    ax.invert_yaxis()   # 90N at top
    ax.set_xlabel("longitude (deg E)")
    ax.set_ylabel("latitude (deg)")
    ax.set_title(f"Horizontal plane (~{height_km:.1f} km)  –  step {step}   "
                 f"t = {step*sec_per_step:.1f} s   |Vh|max = {spd.max():.0f} m/s")
    return pcm

pcm = draw(steps[0])
cb = fig.colorbar(pcm, ax=ax, pad=0.01)
cb.set_label("vertical velocity u (m/s)")
fig.tight_layout()

anim = animation.FuncAnimation(fig, lambda i: draw(steps[i]), frames=len(steps), interval=160)
out = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/radial_movie.gif"
anim.save(out, writer=animation.PillowWriter(fps=6))
print("wrote", out)
