# Score run_plumebals50.sh: smoothing every 50 steps (B) against every 10 (A, basic run output_plumebal3d-66), longitude-277 slice.
# usage: score_plumebals50.py [RUN]     RUN default plumebals50; plumebal3d compares the basic run with itself
import sys,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
lat=90-np.arange(181); box=np.s_[45:106]; far=abs(lat)>52; z=np.arange(61)*.5; RUN=sys.argv[1] if len(sys.argv)>1 else 'plumebals50'
def rd(run,n):
    r=vtk.vtkDataSetReader(); r.SetFileName('output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%(run,n)); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData()
    q={k:vtk_to_numpy(p.GetArray(k)).reshape(61,181).T for k in('temperature','dust','r_imp','rho','u_pert','topography')}
    T=q['temperature']; q['dT']=T-np.median(np.concatenate([T[45:60],T[90:105]]),0)[None]; return q
N=range(100,1001,100); A={n:rd('plumebal3d',n) for n in N}; B={n:rd(RUN,n) for n in N}
def m(q):
    d=q['dust'][box]; W=(d>1).sum(0); i=int(W.argmax()); y=(lat[box][:,None]-15.)
    noise=np.abs(d[2:]-2*d[1:-1]+d[:-2])[d[1:-1]>1].mean()/d[d>1].mean()
    return dict(ground=int(W[0]),wide=int(W[i]),at=i*.5,top=np.nonzero(W)[0].max()*.5,v2=(d*y**2).sum()/d.sum(),hot=q['dT'][box].max(),hottop=np.nonzero((q['dT'][box]>100).any(0))[0].max()*.5,far=q['r_imp'][far].min(),rmin=q['r_imp'].min(),rho=q['rho'].min(),u=(q['u_pert'][box].min(),q['u_pert'][box].max()),noise=noise,dmax=d.max(),fin=all(np.isfinite(v).all() for v in q.values()))
a={n:m(A[n]) for n in N}; b={n:m(B[n]) for n in N}
for n in N:
    for l,q in(('A 10',a[n]),('B 50',b[n])): print('%2.0f s %s ground %2d widest %2d at %.1f km top %4.1f | rms^2 %5.1f | hottest +%4.0f to %.1f km dust max %4.0f | far r %.3f r min %.3f rho min %.4f | u %.0f..%.0f | dust noise %.3f finite %s'%(n*.0606,l,q['ground'],q['wide'],q['at'],q['top'],q['v2'],q['hot'],q['hottop'],q['dmax'],q['far'],q['rmin'],q['rho'],*q['u'],q['noise'],q['fin']))
print('cells of the slice with r <= -0.5:',{n:int((B[n]['r_imp']<=-.4999).sum()) for n in N},' extremes r %.2f T %.0f..%.0f'%(max(B[n]['r_imp'].max() for n in N),min(B[n]['temperature'].min() for n in N),max(B[n]['temperature'].max() for n in N)))
e=b[1000]; print('3. widest - ground at 61 s: %d deg at %.1f km (limit 3, above 1 km): %s'%(e['wide']-e['ground'],e['at'],'holds' if e['wide']-e['ground']>=3 and e['at']>1 else 'does not hold'))
for x,y in((100,500),(500,1000)):
    ga,gb=a[y]['v2']-a[x]['v2'],b[y]['v2']-b[x]['v2']; k=(y-x)/10; s=(ga-gb)/(k*.8); print('4. %d-%d: rms^2 growth A %.1f B %.1f -> per pass %.3f (filter alone 0.25), smoothing share in A %.0f %%, left without smoothing %.1f'%(x,y,ga,gb,s,100*s*k/ga,ga-s*k))
fig,ax=plt.subplots(2,4,figsize=(20,9),sharey=True)
for r,(Q,l) in enumerate(((A,'every 10 steps'),(B,'every 50 steps'))):
    for x,n in zip(ax[r],(100,300,500,1000)):
        q=Q[n]; c=x.contourf(lat[box],z,np.log10(np.maximum(q['dust'][box],1e-2)).T,levels=np.linspace(-2,3,26),cmap='copper',extend='max'); x.contour(lat[box],z,q['dust'][box].T,levels=[1],colors='white'); x.contour(lat[box],z,q['dT'][box].T,levels=[100],colors='yellow'); x.set_title('smoothing %s, %.0f s'%(l,n*.0606)); x.set_xlabel('latitude (deg)')
    ax[r][0].set_ylabel('height (km)')
fig.colorbar(c,ax=ax,label='dust, log10 kg/m3'); RUN!='plumebal3d' and fig.savefig('output_%s-66/compare.png'%RUN,dpi=60)
