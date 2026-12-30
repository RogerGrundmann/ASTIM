# Score run_plumeflt.sh: dust and temperature smoothed with a filter of order 4 or 6 (C) against the basic run
# (A, output_plumefrz-66) and smoothing every 50 steps (B, output_plumebals50-66), longitude-277 slice.
# usage: score_plumeflt.py RUN     RUN = plumeflt4, plumeflt6. Limits: see run_plumeflt.sh
import sys,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
lat=90-np.arange(181); box=np.s_[45:106]; far=abs(lat)>52; z=np.arange(61)*.5; RUN=sys.argv[1]
def rd(run,n):
    r=vtk.vtkDataSetReader(); r.SetFileName('output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%(run,n)); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData()
    q={k:vtk_to_numpy(p.GetArray(k)).reshape(61,181).T for k in('temperature','dust','r_imp','rho','u_pert','topography')}
    T=q['temperature']; q['dT']=T-np.median(np.concatenate([T[45:60],T[90:105]]),0)[None]; return q
N=range(100,1001,100); A={n:rd('plumefrz',n) for n in N}; B={n:rd('plumebals50',n) for n in N}; C={n:rd(RUN,n) for n in N}
def m(q):
    d=q['dust'][box]; W=(d>1).sum(0); i=int(W.argmax()); y=(lat[box][:,None]-15.)
    noise=np.abs(d[2:]-2*d[1:-1]+d[:-2])[d[1:-1]>1].mean()/d[d>1].mean()
    return dict(ground=int(W[0]),wide=int(W[i]),at=i*.5,top=np.nonzero(W)[0].max()*.5,v2=(d*y**2).sum()/d.sum(),hot=q['dT'][box].max(),hottop=np.nonzero((q['dT'][box]>100).any(0))[0].max()*.5,far=q['r_imp'][far].min(),rmin=q['r_imp'].min(),rho=q['rho'].min(),u=(q['u_pert'][box].min(),q['u_pert'][box].max()),noise=noise,dmax=d.max(),fin=all(np.isfinite(v).all() for v in q.values()))
a,b,c=({n:m(Q[n]) for n in N} for Q in (A,B,C))
for n in N:
    for l,q in(('A basic',a[n]),('B 50   ',b[n]),('C order',c[n])): print('%2.0f s %s ground %2d widest %2d at %.1f km top %4.1f | rms^2 %5.1f | hottest +%4.0f to %.1f km dust max %4.0f | far r %.3f rho min %.4f | u %.0f..%.0f | dust noise %.3f finite %s'%(n*.0606,l,q['ground'],q['wide'],q['at'],q['top'],q['v2'],q['hot'],q['hottop'],q['dmax'],q['far'],q['rho'],*q['u'],q['noise'],q['fin']))
ok=lambda x:'ok' if x else 'MISSED'
bd={n:int(((C[n]['r_imp']<=-.4999)|(C[n]['temperature']>=2450)|(C[n]['temperature']<=-240)).sum()) for n in N}
far_=min(c[n]['far'] for n in N); rho=min(c[n]['rho'] for n in N)
print('1. finite:',ok(all(c[n]['fin'] for n in N)))
print('2. cells at a bound',bd,'limit 10; far r %.3f limit -0.15; rho min %.4f:'%(far_,rho),ok(max(bd.values())<=10 and far_>=-.15 and rho>0))
nz=max(c[n]['noise'] for n in N); up=max(c[y][k]/c[x][k] for k in('hot','dmax') for x,y in zip(N,N[1:]))
print('3. dust noise %.3f limit 0.28; hottest air and greatest dust grow at most x%.3f between slices, limit 1.05:'%(nz,up),ok(nz<=.28 and up<=1.05))
g=[q[1000]['v2']-q[500]['v2'] for q in(a,b,c)]; e=[q[500]['v2']-q[100]['v2'] for q in(a,b,c)]
print('4. rms^2 growth 30-61 s: A %.1f B %.1f C %.1f, C/A %.2f limit 0.25:'%(*g,g[2]/g[0]),ok(g[2]<=.25*g[0]),' 6-30 s: A %.1f B %.1f C %.1f'%tuple(e))
w=c[1000]['wide']-c[1000]['ground']; print('5. overhang at 61 s %d deg at %.1f km (limit 3, above 1 km):'%(w,c[1000]['at']),ok(w>=3 and c[1000]['at']>1))
fig,ax=plt.subplots(3,4,figsize=(20,13),sharey=True)
for r,(Q,l) in enumerate(((A,'basic run'),(B,'smoothing every 50'),(C,RUN))):
    for x,n in zip(ax[r],(100,300,500,1000)):
        q=Q[n]; h=x.contourf(lat[box],z[:31],np.log10(np.maximum(q['dust'][box],1e-2)).T[:31],levels=np.linspace(-2,3,26),cmap='copper',extend='max'); x.contour(lat[box],z[:31],q['dust'][box].T[:31],levels=[1],colors='white'); x.contour(lat[box],z[:31],q['dT'][box].T[:31],levels=[100],colors='yellow'); x.set_title('%s, %.0f s'%(l,n*.0606))
    ax[r][0].set_ylabel('height (km)')
fig.colorbar(h,ax=ax,label='dust, log10 kg/m3'); RUN[:8]=='plumeflt' and fig.savefig('output_%s-66/compare.png'%RUN,dpi=60)
