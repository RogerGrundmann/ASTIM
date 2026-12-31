# Score run_calm.sh: buoyancy (calmb) against no buoyancy (calm0) without impact, from the restart files.
# usage: score_calm.py [STEP ...]     limits: see run_calm.sh
import sys,numpy as np
F='t r c u v w zt zr zc zu zv zw'.split(); a0=330.; G=9.8066
def load(run,n):
    a=np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361)
    return {k:np.array(x[1:60,1:180,:360]) for k,x in zip(F,a)}      # interior, without the doubled longitude
def rms(x): return float(np.sqrt((x**2).mean()))
def lim(name,ok): print('%-88s %s'%(name,'ok' if ok else 'MISSED'))
N=[int(x) for x in sys.argv[1:]] or [250,500,750,1000]; R={}; fin=True; uok=hok=rok=True; worst=[0,0,0,0]
la=90-np.arange(1,180)
for n in N:
    A,B=load('calm0',n),load('calmb',n); air=~((A['u']==0)&(A['v']==0)&(A['w']==0)&(A['c']==0)&(B['u']==0)&(B['v']==0)&(B['w']==0))
    fin&=all(np.isfinite(q[k]).all() for q in(A,B) for k in F)
    d={k:(B[k]-A[k])*a0 for k in'uvw'}; u=np.where(air,d['u'],0); ru=float(np.sqrt((d['u'][air]**2).mean())); mu=float(abs(u).max()); rh=float(np.sqrt(((d['v'][air]**2+d['w'][air]**2)/2).mean()))
    dr=float(B['r'][air].min()-A['r'][air].min()); R[n]=ru; worst=[max(worst[0],ru),max(worst[1],mu),max(worst[2],rh),min(worst[3],dr)]
    i,j,k=np.unravel_index(abs(u).argmax(),u.shape)
    print('step %4d (%.0f s): vertical wind rms %.3f (calm0 %.3f), difference rms %.4f, greatest %.3f m/s at %.1f km %d deg %d | horizontal %.4f | r min %.4f / %.4f | T calmb-calm0 rms %.2f, greatest %.1f K | bounds r,t %d rates %d'%(
        n,n*.0606,rms(B['u'][air])*a0,rms(A['u'][air])*a0,ru,mu,(i+1)*.5,la[j],k,rh,A['r'][air].min(),B['r'][air].min(),rms((B['t']-A['t'])[air])*273.15,abs((B['t']-A['t'])[air]).max()*273.15,
        int(((B['r']<=-.5)|(B['t']<=.1)|(B['t']>=10))[air].sum()),int(sum((abs(B[q])>=1-1e-12)[air].sum() for q in F[6:]))))
    print('     rms difference by height (0.5, 5, 10, 15, 20, 25, 29.5 km):',' '.join('%.3f'%rms(d['u'][i][air[i]]) for i in(0,9,19,29,39,49,58)))
lim('1. finite',fin); lim('2. vertical wind difference: rms %.4f (0.1), greatest %.3f m/s (1)'%(worst[0],worst[1]),worst[0]<=.1 and worst[1]<=1)
lim('3. horizontal wind difference: rms %.4f m/s (0.1)'%worst[2],worst[2]<=.1)
if 500 in R and 1000 in R: lim('4. growth 30-61 s %.4f, at most twice that of 0-30 s, %.4f'%(R[1000]-R[500],R[500]),R[1000]-R[500]<=2*R[500])
lim('5. lowest density change against calm0: %+.4f (-0.01)'%worst[3],worst[3]>=-.01)
