import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation

D = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output-66"
IM, KM = 41, 361
JM = 181
L_atm = 20000.0
a0 = 330.0
dt = 0.001
sec_per_step = dt * L_atm / a0
steps = list(range(20, 501, 20))     # every 20 steps
J_LONGAL = 70
lat_deg = 90 - J_LONGAL * (180.0 / (JM - 1))   # 20 N

def load(step, field):
    f = open(f"{D}/[66Ma_Golonka.xyz]_Yuc_longal_{J_LONGAL}_{step}.vtk").read().splitlines()
    for idx, l in enumerate(f):
        if l.startswith("SCALARS " + field + " "):
            data = [float(x) for x in f[idx+2:idx+2+IM*KM]]
            return np.array(data).reshape(IM, KM)     # [i][k]
    raise KeyError(field)

height = np.arange(IM) * (L_atm / (IM - 1)) / 1000.0   # km
xi = np.arange(KM)                                     # longitude index
yi = np.arange(IM)                                     # height index

# consistent symmetric colour scale for vertical velocity u
allu = np.concatenate([np.abs(load(s, "u")).ravel() for s in steps])
vmax = np.percentile(allu, 97) or 1.0

fig, ax = plt.subplots(figsize=(12, 3.4))

def draw(step):
    ax.clear()
    u = load(step, "u")   # vertical velocity, m/s
    w = load(step, "w")   # zonal velocity, m/s
    spd = np.hypot(u, w)
    pcm = ax.pcolormesh(xi, yi, u, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    # streamlines of the in-plane (w = along x = longitude, u = along y = height) flow
    ax.streamplot(xi, yi, w, u, color="k", density=1.4, linewidth=0.6, arrowsize=0.7)
    lonticks = np.linspace(0, KM-1, 7)
    ax.set_xticks(lonticks)
    ax.set_xticklabels([f"{t*360/(KM-1):.0f}" for t in lonticks])
    ax.set_yticks(np.linspace(0, IM-1, 5))
    ax.set_yticklabels([f"{h:.0f}" for h in np.linspace(0, height[-1], 5)])
    ax.set_xlabel("longitude (deg E)")
    ax.set_ylabel("height (km)")
    ax.set_title(f"Zonal plane (lat {lat_deg:.0f}N)  –  step {step}   "
                 f"t = {step*sec_per_step:.1f} s   |V|max = {spd.max():.0f} m/s")
    return pcm

pcm = draw(steps[0])
cb = fig.colorbar(pcm, ax=ax, pad=0.01)
cb.set_label("vertical velocity u (m/s)")
fig.tight_layout()

anim = animation.FuncAnimation(fig, lambda i: draw(steps[i]), frames=len(steps), interval=160)
out = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/zonal_movie.gif"
anim.save(out, writer=animation.PillowWriter(fps=6))
print("wrote", out)
