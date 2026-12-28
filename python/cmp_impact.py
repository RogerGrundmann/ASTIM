# Compare the impact in runs with the original and the corrected pressure sign, steps 100 .. 500.
# The pressure wave is p_imp minus the run without the impact and with the same sign.
import sys; sys.path.insert(0,'plume3d')
import rd,numpy as np
from concurrent.futures import ProcessPoolExecutor as X
la=np.radians(90-np.arange(181)); lo=np.radians(np.arange(361)); b0,l0=np.radians(15),np.radians(275)
ang=np.degrees(np.arccos(np.clip(np.sin(la)[None]*np.sin(b0)+np.cos(la)[None]*np.cos(b0)*np.cos(lo[:,None]-l0),-1,1)))
def f(a):
    run,ctl,it=a
    def g(r,v): rd.P=r+'/[66Ma_Golonka.xyz]_Yuc_panorama_%d.vts'; return rd.rd(it,v)
    d=g(run,['temperature','dust','u_pert','v_pert','w_pert','p_imp']); c=g(ctl,['p_imp'])
    A=np.cos(la)[None]; a_=ang[:-1]; w=d['u_pert']; q=d['dust']; M=q[:-1]>1; n4=a_<4
    mid=(w[:-1,:,1:11]*A[...,None])[n4].sum()/(np.broadcast_to(A,a_.shape)[n4].sum()*10)
    s=np.sqrt(d['u_pert']**2+d['v_pert']**2+d['w_pert']**2)[:-1]
    dp=(d['p_imp']-c['p_imp'])[:-1]*1e4; k=np.unravel_index(np.abs(dp).argmax(),dp.shape); W=np.abs(dp)>10
    cold=d['temperature'].min()
    return it,run,round(float(d['temperature'].max())),round(float(cold),1),round(float(mid),1),round(float(s.max())),round(float(a_[M.any(2)].max()),1),float(np.nonzero(M)[2].max()*.5),round(float(q.max())),round(float(dp.max())),round(float(dp.min())),round(float(a_[k[0],k[1]]),1),k[2]*.5,round(float(a_[W[:,:,1:4].any(2)].max()),1) if W[:,:,1:4].any() else None, round(float(np.sqrt((dp[a_<30]**2).mean())),1)
if __name__=='__main__':
    # usage: cmp_impact.py [<run>:<control without impact, same settings> ...]
    P=[x.split(':') for x in sys.argv[1:]] or (('output_fix-66','output_noimp-66'),('output_fixsign-66','output_sign-66'))
    J=[(r,c,n) for n in(100,200,300,400,500) for r,c in P]
    with X(5) as p: R=list(p.map(f,J))
    print('step run | Tmax Tmin | centre wind, fastest m/s | dust reach deg, top km, max | wave max, min hPa, at deg, km | reach deg 0.5-1.5 km (>10 hPa) | rms within 30 deg hPa')
    for x in R: print(*x)
