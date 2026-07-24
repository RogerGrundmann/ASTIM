import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation

D = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output-66"
IM, JM = 41, 181
L_atm = 20000.0
a0 = 330.0
dt = 0.001
sec_per_step = dt * L_atm / a0   # physical seconds per step
steps = list(range(20, 501, 20))   # every 20 steps: 20,40,...,500 (25 frames)

def load(step, field):
    f = open(f"{D}/[66Ma_Golonka.xyz]_Yuc_zonal_277_{step}.vtk").read().splitlines()
    for idx, l in enumerate(f):
        if l.startswith("SCALARS " + field + " "):
            data = [float(x) for x in f[idx+2:idx+2+IM*JM]]
            # dump_zonal order: i outer, j inner  ->  arr[i][j]
            return np.array(data).reshape(IM, JM)
    raise KeyError(field)

# axes: latitude (deg, 90N .. 90S) on x via index, height (km) on y
lat = 90.0 - np.arange(JM) * (180.0 / (JM - 1))     # 90 .. -90
height = np.arange(IM) * (L_atm / (IM - 1)) / 1000.0 # km
xi = np.arange(JM)
yi = np.arange(IM)

# consistent colour scale across frames: symmetric, robust percentile of u (m/s)
allu = np.concatenate([np.abs(load(s, "u")).ravel() for s in steps])
vmax = np.percentile(allu, 97)
if vmax <= 0: vmax = 1.0

fig, ax = plt.subplots(figsize=(11, 3.6))

def draw(step):
    ax.clear()
    u = load(step, "u")   # vertical velocity, m/s
    v = load(step, "v")   # meridional velocity, m/s
    spd = np.hypot(u, v)
    pcm = ax.pcolormesh(xi, yi, u, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    # streamlines of the in-plane (v = along x, u = along y) flow
    ax.streamplot(xi, yi, v, u, color="k", density=1.3, linewidth=0.6,
                  arrowsize=0.7)
    latticks = [0, 45, 90, 135, 180]
    ax.set_xticks(latticks)
    ax.set_xticklabels([f"{int(90 - t*180/(JM-1))}" for t in latticks])
    ytk = np.linspace(0, IM-1, 5)
    ax.set_yticks(ytk)
    ax.set_yticklabels([f"{h:.0f}" for h in np.linspace(0, height[-1], 5)])
    ax.set_xlabel("latitude (deg,  N  →  S)")
    ax.set_ylabel("height (km)")
    ax.set_title(f"Meridional plane (lon 277)  –  step {step}   "
                 f"t = {step*sec_per_step:.1f} s   |V|max = {spd.max():.0f} m/s")
    return pcm

pcm = draw(steps[0])
cb = fig.colorbar(pcm, ax=ax, pad=0.01)
cb.set_label("vertical velocity u (m/s)")
fig.tight_layout()

def update(i):
    draw(steps[i])

anim = animation.FuncAnimation(fig, update, frames=len(steps), interval=160)
out = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/meridional_movie.gif"
anim.save(out, writer=animation.PillowWriter(fps=6))
print("wrote", out)
