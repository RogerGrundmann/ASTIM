import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib.colors import LogNorm, Normalize
from matplotlib.cm import ScalarMappable

D = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output-66"
IM, JM, KM = 41, 181, 361
L_atm, a0, dt = 20000.0, 330.0, 0.001
sec = dt * L_atm / a0
steps = list(range(20, 501, 20))
km_h = np.linspace(0, L_atm/1000.0, 5)

def rd(kind, step, field, shape):
    tag = {"z": f"zonal_277", "l": f"longal_70", "r": f"radial_1"}[kind]
    f = open(f"{D}/[66Ma_Golonka.xyz]_Yuc_{tag}_{step}.vtk").read().splitlines()
    for idx, l in enumerate(f):
        if l.startswith("SCALARS " + field + " "):
            n = shape[0]*shape[1]
            return np.array([float(x) for x in f[idx+2:idx+2+n]]).reshape(shape)
    raise KeyError(field)

# fixed colour scales across frames
vmax_m = np.percentile(np.concatenate([np.abs(rd("z",s,"u",(IM,JM))).ravel() for s in steps]), 97)
vmax_z = np.percentile(np.concatenate([np.abs(rd("l",s,"u",(IM,KM))).ravel() for s in steps]), 97)
vmax_r = np.percentile(np.concatenate([np.abs(rd("r",s,"u",(JM,KM))).ravel() for s in steps]), 97)
dmax   = max(rd("z",s,"dust",(IM,JM)).max() for s in steps)

nrm_m, nrm_z, nrm_r = (Normalize(-v, v) for v in (vmax_m, vmax_z, vmax_r))
nrm_d = LogNorm(vmin=1.0, vmax=dmax)
dcmap = plt.get_cmap("inferno").copy(); dcmap.set_under("#f7f7f7")

xj, xk, yi, yj = np.arange(JM), np.arange(KM), np.arange(IM), np.arange(JM)
LAT = [0,45,90,135,180]; LATL = [str(int(90-t*180/(JM-1))) for t in LAT]
LON = np.linspace(0,KM-1,7); LONL = [f"{t*360/(KM-1):.0f}" for t in LON]

fig, axs = plt.subplots(2, 2, figsize=(15, 8))
(aM, aZ), (aR, aD) = axs
for a, sm, lab in [(aM, ScalarMappable(nrm_m,"RdBu_r"), "u (m/s)"),
                   (aZ, ScalarMappable(nrm_z,"RdBu_r"), "u (m/s)"),
                   (aR, ScalarMappable(nrm_r,"RdBu_r"), "u (m/s)"),
                   (aD, ScalarMappable(nrm_d,dcmap),   "dust (kg/m³)")]:
    cb = fig.colorbar(sm, ax=a, pad=0.01, extend=("min" if lab.startswith("dust") else "neither"))
    cb.set_label(lab)

def draw(step):
    t = step*sec
    # meridional (lat x height): shade u, streamlines (v,u)
    aM.clear()
    u = rd("z",step,"u",(IM,JM)); v = rd("z",step,"v",(IM,JM))
    aM.pcolormesh(xj, yi, u, cmap="RdBu_r", norm=nrm_m, shading="auto")
    aM.streamplot(xj, yi, v, u, color="k", density=1.1, linewidth=0.45, arrowsize=0.6)
    aM.set_xticks(LAT); aM.set_xticklabels(LATL)
    aM.set_yticks(np.linspace(0,IM-1,5)); aM.set_yticklabels([f"{h:.0f}" for h in km_h])
    aM.set_title(f"Meridional (lon 277)"); aM.set_xlabel("lat (N→S)"); aM.set_ylabel("height km")
    # zonal (lon x height): shade u, streamlines (w,u)
    aZ.clear()
    u = rd("l",step,"u",(IM,KM)); w = rd("l",step,"w",(IM,KM))
    aZ.pcolormesh(xk, yi, u, cmap="RdBu_r", norm=nrm_z, shading="auto")
    aZ.streamplot(xk, yi, w, u, color="k", density=1.2, linewidth=0.45, arrowsize=0.6)
    aZ.set_xticks(LON); aZ.set_xticklabels(LONL)
    aZ.set_yticks(np.linspace(0,IM-1,5)); aZ.set_yticklabels([f"{h:.0f}" for h in km_h])
    aZ.set_title("Zonal (lat 20N)"); aZ.set_xlabel("lon °E"); aZ.set_ylabel("height km")
    # radial (lat x lon map): shade u, streamlines (w,v)
    aR.clear()
    u = rd("r",step,"u",(JM,KM)); v = rd("r",step,"v",(JM,KM)); w = rd("r",step,"w",(JM,KM))
    aR.pcolormesh(xk, yj, u, cmap="RdBu_r", norm=nrm_r, shading="auto")
    aR.streamplot(xk, yj, w, v, color="k", density=1.5, linewidth=0.4, arrowsize=0.5)
    aR.set_xticks(LON); aR.set_xticklabels(LONL)
    aR.set_yticks(LAT); aR.set_yticklabels(LATL); aR.invert_yaxis()
    aR.set_title("Horizontal (~0.5 km)"); aR.set_xlabel("lon °E"); aR.set_ylabel("lat")
    # dust (meridional): log dust + faint streamlines
    aD.clear()
    dust = rd("z",step,"dust",(IM,JM)); u = rd("z",step,"u",(IM,JM)); v = rd("z",step,"v",(IM,JM))
    aD.pcolormesh(xj, yi, dust, cmap=dcmap, norm=nrm_d, shading="auto")
    aD.streamplot(xj, yi, v, u, color="0.4", density=1.0, linewidth=0.4, arrowsize=0.5)
    aD.set_xticks(LAT); aD.set_xticklabels(LATL)
    aD.set_yticks(np.linspace(0,IM-1,5)); aD.set_yticklabels([f"{h:.0f}" for h in km_h])
    aD.set_title("Dust (lon 277)"); aD.set_xlabel("lat (N→S)"); aD.set_ylabel("height km")
    fig.suptitle(f"ASTIM 66 Ma impact   –   step {step}   t = {t:.1f} s", fontsize=14)

draw(steps[0])
fig.tight_layout(rect=[0,0,1,0.97])
anim = animation.FuncAnimation(fig, lambda i: draw(steps[i]), frames=len(steps), interval=160)
out = "/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/combined_movie.gif"
anim.save(out, writer=animation.PillowWriter(fps=6))
print("wrote", out)
