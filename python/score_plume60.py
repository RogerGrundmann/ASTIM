# Score run_plume60.sh: the earlier plume (config_fixsign.xml) from 30 to 60 s, longitude-277 slice.
import sys,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
lat=90-np.arange(181); box=np.s_[45:106]
def rd(n):
    r=vtk.vtkDataSetReader(); r.SetFileName('output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%('fixsign' if n<=500 else 'plume60',n)); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData()
    q={k:vtk_to_numpy(p.GetArray(k)).reshape(41,181).T for k in('temperature','dust','r_imp','rho','u_pert')}
    T=q['temperature']; q['dT']=T-np.median(np.concatenate([T[45:60],T[90:105]]),0)[None]; return q
N=[100,200,300,400,480,500,520,600,700,800,900,1000]; Q={n:rd(n) for n in N}
hot=lambda q:q['dT'][box].max(); wid=lambda q,k,l,i:int((q[k][box][:,i]>l).sum())
far=abs(lat)>52; bad=[n for n in N if not all(np.isfinite(v).all() for v in Q[n].values())]; print('1. not finite at',bad or 'none')
v2=lambda q:np.sqrt((q['dust'][box]*(lat[box][:,None]-15.)**2).sum()/q['dust'][box].sum())
for nm,f in(('hottest',hot),('dust rms width',v2),('widest dust',lambda q:max(wid(q,'dust',1,i) for i in range(41)))):
    a,b,c=[f(Q[n]) for n in(480,500,520)]; print('2. %s 480/500/520: %.3f %.3f %.3f  before %.3f after %.3f %s'%(nm,a,b,c,b-a,c-b,'ok' if abs(c-b)<=2*abs(b-a) else 'MISSED'))
for n in N:
    q=Q[n]; D=[wid(q,'dust',1,i) for i in range(41)]; H=[wid(q,'dT',100,i) for i in range(41)]
    print('%4d %2.0f s hottest +%4.0f dust max %5.1f rms width %.2f deg | dust deg at 0/2/4/6/8/10/12 km %s widest %d at %.1f km top %.1f | hot %s top %.1f | centre wind %.1f | far r min %.3f %s rho min %.4f'%(n,n*.0606,hot(q),q['dust'][box].max(),v2(q),D[0:25:4],max(D),np.argmax(D)*.5,max([i for i in range(41) if D[i]],default=0)*.5,H[0:17:4],max([i for i in range(41) if H[i]],default=0)*.5,q['u_pert'][71:80,1:11].mean(),q['r_imp'][far].min(),'ok' if n<=500 or q['r_imp'][far].min()>=-.15 else 'MISSED',q['rho'].min()))
fig,ax=plt.subplots(2,3,figsize=(17,9),sharey=True)
for a,n in zip(ax.ravel(),(100,300,500,600,800,1000)):
    q=Q[n]; z=np.arange(41)*.5; m=a.contourf(lat[box],z,np.log10(np.maximum(q['dust'][box],1e-2)).T,levels=np.linspace(-2,3,26),cmap='copper'); a.contour(lat[box],z,q['dust'][box].T,levels=[1],colors='white'); a.contour(lat[box],z,q['dT'][box].T,levels=[100],colors='yellow'); a.set_title('%.0f s'%(n*.0606)); a.set_xlabel('latitude (deg)'); a.set_ylabel('height (km)')
fig.colorbar(m,ax=ax,label='dust, log10 kg/m3'); fig.suptitle('White: dust 1 kg/m3. Yellow: 100 C warmer than the surroundings.'); fig.savefig('output_plume60-66/plume60.png',dpi=65)
