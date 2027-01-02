# Figure plume_rise.png of the README: the impact plume 30, 61, 91 and 121 s after the impact, slice at 83 deg W from
# the ParaView files, in the proportions of the model (planet of 20 km radius, 1 deg = 350 m at the ground).
# Run of ASTIM-BUOYANCY with lift and cooling of rising air (run_latek.sh): output_latep-66, output_latebk-66.
# usage: plot_plume_rise.py [PICTURE]
import sys,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
INK,SOFT,GROUND='#191919','#666666','#b9b9b6'; R=20.; J0=75                # J0: latitude row of the impact
def read(run,n):
    s=open('output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%(run,n)).read(); a={}
    for p in s.split('SCALARS ')[1:]:
        name,v=p.split(None,1)[0],p.split('LOOKUP_TABLE',1)[1].split('VECTORS')[0].split()[1:]; a[name]=np.array(v[:181*61],float).reshape(61,181)
    return a
h=.5*np.arange(61)[:,None]; an=np.radians(np.arange(181)-J0)[None,:]; X,Y=(R+h)*np.sin(an),(R+h)*np.cos(an)-R
dust=LinearSegmentedColormap.from_list('dust',['#fde6d8','#f9b48f','#f47230','#b9480f','#6e2806'])
f,ax=plt.subplots(1,4,figsize=(13,5.3),sharey=True,facecolor='white'); f.subplots_adjust(.055,.2,.925,.80,wspace=.06)
for q,(run,n) in zip(ax,(('latep',500),('latebk',1000),('latebk',1500),('latebk',2000))):
    a=read(run,n); d=a['dust']; w=np.abs(np.degrees(an[0]))<=40; top=(np.nonzero((d[:,w]>.01*d[:,w].max()).any(1))[0].max())*.5
    m=q.contourf(X,Y,np.maximum(d,.01),cmap=dust,norm=LogNorm(1,600),levels=np.geomspace(1,600,60))
    for i,j in zip(*np.nonzero(a['topography'][:,20:130]>.5)):              # cells of rock
        e=np.radians(j+20-J0+np.array([-.5,.5,.5,-.5])); g=R+np.array([0,0,.5,.5])+.5*i-.25*(i>0); q.fill(g*np.sin(e),g*np.cos(e)-R,facecolor=GROUND,edgecolor=GROUND,lw=.8,zorder=3)
    q.contour(X,Y,a['temperature'],[100.],colors=INK,linewidths=1.6,linestyles='--')
    t=np.radians(np.linspace(-60,60,200)); q.fill_between(R*np.sin(t),R*np.cos(t)-R,-9,color=GROUND,lw=0)
    q.set(xlim=(-9.5,9.5),ylim=(-3,21),aspect='equal'); q.set_title('%.0f s'%(n*.0606),color=INK,fontsize=15,loc='left',fontweight='bold')
    q.text(.97,1.025,'dust top %.1f km'%top,transform=q.transAxes,ha='right',color=SOFT,fontsize=11)
    for s in q.spines.values(): s.set_visible(False)
    q.grid(axis='y',color='#e6e6e4',lw=.7); q.set_axisbelow(True); q.tick_params(colors=SOFT,length=0,labelsize=10); q.set_xticks((-5,0,5)); q.set_yticks((0,5,10,15,20))
    print(run,n,'dust top %.1f km, hottest %.0f C, fastest rising air %.0f m/s in the slice'%(top,a['temperature'].max(),a['u'].max()))
ax[0].set_ylabel('Height above the impact, km',color=SOFT,fontsize=11); f.text(.49,.12,'Distance from the impact, km (north left, south right)',ha='center',color=SOFT,fontsize=11)
c=f.colorbar(m,cax=f.add_axes([.94,.25,.012,.5])); c.set_ticks([1,10,100]); c.set_ticklabels(['1','10','100']); c.minorticks_off(); c.set_label('Dust (model value, log scale)',color=SOFT,fontsize=11); c.ax.tick_params(colors=SOFT,labelsize=10); c.outline.set_visible(False)
f.text(.055,.925,'The impact plume rises: simulated dust cloud in the first two minutes',color=INK,fontsize=17,fontweight='bold')
f.text(.055,.02,'Inside the dashed line the air is hotter than 100 °C. Grey: ground and mountains.\nVertical slice at 83° W, in the proportions of the model, which uses a planet of 20 km radius.',color=SOFT,fontsize=10.5)
f.savefig(sys.argv[1] if len(sys.argv)>1 else '../plume_rise.png',dpi=130)
