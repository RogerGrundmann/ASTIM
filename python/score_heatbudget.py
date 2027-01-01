# Sources of the heat growth in run_later.sh and run_latec.sh (ASTIM-BUOYANCY), from the restart files. Mass-weighted heat above the ground level, near the impact.
# usage: score_heatbudget.py [SUFFIX of the runs, default r]
import sys,numpy as np
X=sys.argv[1] if len(sys.argv)>1 else 'r'
F='t r c u v w zt zr zc zu zv zw'.split(); dt=25*.0606*330/20000
J,K=np.s_[40:111],np.s_[240:312]
rm=(1+.025*np.arange(61))[:,None,None]; d=np.radians(1); th=np.radians(np.arange(40,111.))[None,:,None]; S=np.sin(th); sc=np.maximum(.4,S); ct=np.cos(th)/sc
W=rm**2*S
def g(f): return np.gradient(f,.025,axis=0),np.gradient(f,d,axis=1)/rm,np.gradient(f,d,axis=2)/rm/sc
for run in('late0'+X,'lateb'+X):
    print(run,'| all rates in % of the heat at step 500, per second'); P=None
    for n in(500,525,550,575,600):
        m=np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361)
        q={k:np.array(m[i][:,J,K]) for i,k in enumerate(F) if k not in('c','zc','zu','zv','zw')}
        T0=np.median(np.array(m[0][:,J,:-1]),2,keepdims=True); a=q['t']-T0; R=1+q['r']
        L=(a*R*W)[:,5:-5,5:-5].sum((1,2)); 
        if n==500: H=L.sum()
        I=np.s_[1:-1,5:-5,5:-5]; c=100/H*330/20000; s=lambda x:(x*W)[I].sum()*c
        u,v,w=q['u'],q['v'],q['w']; tr,tt,tp=g(q['t']); adv=u*tr+v*tt+w*tp
        fr=[R*x for x in(u,v,w)]; A=g(fr[0]); B=g(fr[1]); C=g(fr[2]); div=A[0]+(2*fr[0]+fr[1]*ct)/rm+B[1]+C[2]
        fx=(u*R*a*rm**2*S)[:,5:-5,5:-5].sum((1,2)); ground=(fx[0]+fx[1])/2/.025*c
        o='' if P is None else 'seen %+.2f (ground level %+.2f, above %+.2f) '%tuple(100*x/(25*.0606)/H for x in((L-P).sum(),(L-P)[0],(L-P)[1:].sum()))
        print('%d %-58s | heat rate loose from wind %+.2f, density rate loose from wind %+.2f, inflow from ground %+.2f'%(n,o,s(R*(q['zt']+adv)),s(a*(q['zr']+div)),ground)); P=L
