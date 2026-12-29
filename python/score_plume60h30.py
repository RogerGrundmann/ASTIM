# Score run_plume60h30.sh: top at 30 km (B) against 20 km (A, basic run). Argument: folder with e<step>.npz of A
# (plume3d_60s/ex.py) and h<step>.npz of B (plume3d_60s/ex.py, second argument).
import sys,numpy as np
la=np.radians(90-np.arange(181)); lo=np.radians(np.arange(361)); b0,l0=np.radians(15),np.radians(275)
a=np.degrees(np.arccos(np.clip(np.sin(la)[None]*np.sin(b0)+np.cos(la)[None]*np.cos(b0)*np.cos(lo[:,None]-l0),-1,1)))[:-1]; W=np.broadcast_to(np.cos(la)[None],a.shape); near=a<30
def m(d):
    q,u,T=d['dust'][:-1],d['u_pert'][:-1],d['temperature'][:-1]; M=q>1; c=a<4
    return dict(reach=a[M.any(2)].max(),top=np.nonzero(M)[2].max()*.5,hot=T.max(),mid=(u[...,1:11]*W[...,None])[c].sum()/(W[c].sum()*10),u=u,fin=all(np.isfinite(d[k]).all() for k in d.files))
for n in range(100,1001,100):
    A,B=[m(np.load(f'{sys.argv[1]}/{p}{n}.npz')) for p in 'eh']; D=dict(reach=abs(A['reach']-B['reach']),top=abs(A['top']-B['top']),hot=100*abs(B['hot']/A['hot']-1),mid=abs(A['mid']-B['mid'])); L=dict(reach=1,top=.5,hot=1,mid=.5)
    s=lambda u,i:100*W[near&(u[...,i]>3)].sum()/W[near].sum(); du=(B['u'][...,:41]-A['u'])[near]; ni=B['u'].shape[2]
    print('%2.0f s'%(n*.0606),' '.join('%s %.2f/%.2f%s'%(k,A[k],B[k],'' if n>700 else ' ok' if D[k]<=L[k] else ' MISSED') for k in L),'| rising >3 m/s, %% of area, B at 10/15/20/25/29.5 km:',[round(s(B['u'],i)) for i in(20,30,40,50,ni-2)],'A at 20 km: %.0f'%s(A['u'],40),'| rms difference of u at 5/10/15/19.5 km:',[round(float(np.sqrt((du[:,i]**2).mean())),2) for i in(10,20,30,39)],'| max u at 29.5 km %.2f'%B['u'][near][:,ni-2].max(),('ok' if B['u'][near][:,ni-2].max()<=.5 else 'MISSED') if n==1000 else '','' if B['fin'] else 'NOT FINITE')
