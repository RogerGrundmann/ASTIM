# What the equations give as heat growth in the runs of ASTIM-BUOYANCY with stored rates tied to the wind, from the
# restart files: % of the heat at step 500 per second. usage: score_heatsource.py [SUFFIX of the runs, default i]
import os,sys,numpy as np
X=sys.argv[1] if len(sys.argv)>1 else 'i'
F='t r c u v w zt zr zc zu zv zw'.split(); dt=25*.0606*330/20000
J,K=np.s_[40:111],np.s_[240:312]
rm=(1+.025*np.arange(61))[:,None,None]; d=np.radians(1); th=np.radians(np.arange(40,111.))[None,:,None]; S=np.sin(th); sc=np.maximum(.4,S); ct=np.cos(th)/sc
W=rm**2*S
def g(f): return np.gradient(f,.025,axis=0),np.gradient(f,d,axis=1)/rm,np.gradient(f,d,axis=2)/rm/sc
m0=np.memmap('output_latep-66/[66Ma_Golonka.xyz]_ImpactSound_500.bin',dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); t0=np.array(m0[0][:,J]); H=((t0-np.median(t0[:,:,:-1],2,keepdims=True))[:,:,K]*(1+np.array(m0[1][:,J,K]))*W)[:,5:-5,5:-5].sum()
for run in('late0'+X,'lateb'+X):
    print(run,'| all rates in % of the heat at step 500, per second'); P=None
    for n in(525,550,575,600,700,800,900,1000):
        if not os.path.exists('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n)): break   # run stopped early
        m=np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361)
        q={k:np.array(m[i][:,J,K]) for i,k in enumerate(F) if k not in('c','zc','zu','zv','zw')}
        T0=np.median(np.array(m[0][:,J,:-1]),2,keepdims=True); a=q['t']-T0; R=1+q['r']
        L=(a*R*W)[:,5:-5,5:-5].sum((1,2)); 
        I=np.s_[1:-1,5:-5,5:-5]; c=100/H*330/20000; s=lambda x:(x*W)[I].sum()*c
        u,v,w=q['u'],q['v'],q['w']; tr,tt,tp=g(q['t']); adv=u*tr+v*tt+w*tp
        fr=[R*x for x in(u,v,w)]; A=g(fr[0]); B=g(fr[1]); C=g(fr[2]); div=A[0]+(2*fr[0]+fr[1]*ct)/rm+B[1]+C[2]
        fx=(u*R*a*rm**2*S)[:,5:-5,5:-5].sum((1,2)); ground=(fx[0]+fx[1])/2/.025*c
        bg=-s(R*(u*np.gradient(T0[:,:,0],.025,axis=0)[:,:,None]+v*np.gradient(T0[:,:,0],d,axis=1)[:,:,None]/rm)); rate=s(R*q['zt']+a*q['zr'])
        seen='' if P is None else 'seen since last %+.2f, '%(100*(L.sum()-P[1])/((n-P[0])*.0606)/H); P=(n,L.sum())
        print('%4d %srate of the equations now %+.2f = air carried through the background temperature %+.2f + inflow from the ground %+.2f + rest %+.2f'%(n,seen,rate,bg,ground,rate-bg-ground))
