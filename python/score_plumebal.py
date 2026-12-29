# Score run_plumebal.sh: does the plume keep its shape with the corrected background (ASTIM-RGAP)?
# usage: score_plumebal.py [RUN [STEP]]     compares output_RUN-66 (default plumebal) with output_plume60h30-66 at STEP (default 500)
# overhang: on the north side of the slice at 83 W, widest dust minus dust at 0.5 km
import sys,mmap,re,numpy as np
la=np.radians(90-np.arange(181)); lo=np.radians(np.arange(361)); b0,l0=np.radians(15),np.radians(275)   # impact
a=np.degrees(np.arccos(np.clip(np.sin(la)[None]*np.sin(b0)+np.cos(la)[None]*np.cos(b0)*np.cos(lo[:,None]-l0),-1,1)))[:-1]; W=np.broadcast_to(np.cos(la)[None],a.shape)
def rd(run,step=500):
    f=open(f'output_{run}-66/[66Ma_Golonka.xyz]_Yuc_panorama_{step}.vts','rb'); m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ); im,jm,km=map(int,re.search(rb'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"',m).groups()); d={}
    for k in('dust','temperature','u_pert','r_imp'):
        i=m.find(b'>',m.find(b'Name="%s"'%k.encode()))+1; d[k]=np.array(m[i:m.find(b'</DataArray>',i)].split(),np.float32).reshape(km,jm,im)[:-1]
    M=d['dust']>1; w=np.array([a[M[...,i]].max() if M[...,i].any() else 0 for i in range(im)]); c=a<4; far=a>67   # poleward / far side
    N=M[277]; nn=np.array([(90-np.nonzero(N[:,i])[0].min()-15) if N[:,i].any() else 0 for i in range(im)])
    return dict(over=float(nn.max()-nn[1]),reach=w.max(),top=np.nonzero(M)[2].max()*.5,**{'w%d'%z:w[2*z] for z in(1,3,5,7)},hot=d['temperature'].max(),wind=(d['u_pert'][...,1:11]*W[...,None])[c].sum()/(W[c].sum()*10),far=d['r_imp'][far].min()/1.2041,fin=all(np.isfinite(x).all() for x in d.values()))
if __name__=='__main__':
    v=sys.argv[1:]; run=v[0] if v else 'plumebal'; step=int(v[1]) if len(v)>1 else 500; A,B=rd('plume60h30',step),rd(run,step)
    L=dict(reach=(1,'dust reach, deg'),top=(.5,'dust top, km'),**{'w%d'%z:(2,'dust reach at %d km height, deg'%z) for z in(1,3,5,7)},over=(2,'overhang on the north side, deg'),hot=(.05*A['hot'],'hottest air, C'),wind=(1,'mean vertical wind at the centre to 5 km, m/s'))
    for k,(l,n) in L.items(): print('%-52s before %8.2f now %8.2f difference %+.2f limit %.2f %s'%(n,A[k],B[k],B[k]-A[k],l,'ok' if abs(A[k]-B[k])<=l+1e-6 else 'MISSED'))
    print('lowest density change far from the impact: before %.3f now %.3f limit -0.115 %s'%(A['far'],B['far'],'ok' if B['far']>=-.115 else 'MISSED'),'' if B['fin'] else 'NOT FINITE')
