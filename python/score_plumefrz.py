# Score run_plumefrz.sh: use_frozen_neighbours (B) against the basic run (A, output_plumebal3d-66), longitude-277 slice.
# usage: score_plumefrz.py [RUN [BASE]]     BASE: the run compared with, default plumebal3d
#        plumebal3d compares the basic run with itself. Limits: see run_plumefrz.sh
import sys,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
RUN=sys.argv[1] if len(sys.argv)>1 else 'plumefrz'; BASE=sys.argv[2] if len(sys.argv)>2 else 'plumebal3d'; N=range(100,1001,100)
lat=90-np.arange(181); box=np.s_[45:106]; far=abs(lat)>52; cen=abs(lat-15)<4
def m(run,n):
    r=vtk.vtkDataSetReader(); r.SetFileName('output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%(run,n)); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData()
    q={k:vtk_to_numpy(p.GetArray(k)).reshape(61,181).T.astype(float) for k in('temperature','dust','r_imp','rho','u_pert')}
    T=q['temperature']; dT=(T-np.median(np.concatenate([T[45:60],T[90:105]]),0)[None])[box]; d=q['dust'][box]; W=(d>1).sum(0); y=lat[box][:,None]-15.
    return dict(ground=W[0],widest=W.max(),top=np.nonzero(W)[0].max()*.5,width2=(d*y**2).sum()/d.sum(),hot=dT.max(),wind=q['u_pert'][cen,1:11].mean(),
        noise=np.abs(d[2:]-2*d[1:-1]+d[:-2])[d[1:-1]>1].mean()/d[d>1].mean(),far=q['r_imp'][far].min(),rho=q['rho'].min(),
        bound=((q['r_imp']<=-.4999)|(T>=2450)|(T<=-240)).sum(),fin=all(np.isfinite(v).all() for v in q.values()))
A={n:m(BASE,n) for n in N}; B={n:m(RUN,n) for n in N}
K='ground widest top width2 hot wind noise far'.split()
print('step      '+' '.join('%15s'%k for k in K))
for n in N: print('%4d A / B '%n+' '.join('%7.3f/%7.3f'%(A[n][k],B[n][k]) for k in K))
def lim(name,ok): print('%-78s %s'%(name,'ok' if ok else 'MISSED'))
D=lambda k:max(abs(B[n][k]-A[n][k]) for n in N); R=lambda k:max(abs(B[n][k]/A[n][k]-1) for n in N)
lim('1. finite in all slices',all(B[n]['fin'] for n in N))
b,f,h=max(B[n]['bound'] for n in N),min(B[n]['far'] for n in N),min(B[n]['rho'] for n in N)
lim('2. cells at a bound %d (10), far density %.3f (-0.15), lowest density %.4f (0)'%(b,f,h),b<=10 and f>=-.15 and h>0)
lim('3. dust noise at most x%.2f of the basic run (1.10)'%max(B[n]['noise']/A[n]['noise'] for n in N),max(B[n]['noise']/A[n]['noise'] for n in N)<=1.1)
lim('4. plume: ground %d, widest %d deg (2), top %.1f km (0.5), width^2 %.1f %%, hottest %.1f %% (5)'%(D('ground'),D('widest'),D('top'),100*R('width2'),100*R('hot')),D('ground')<=2 and D('widest')<=2 and D('top')<=.5 and R('width2')<=.05 and R('hot')<=.05)
lim('5. mean vertical wind at the centre to 5 km: %.2f m/s (1)'%D('wind'),D('wind')<=1)
