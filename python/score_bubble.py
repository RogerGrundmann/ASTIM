# Score run_bubble.sh from the restart files against two one-dimensional calculations. Limits: see run_bubble.sh
# usage: score_bubble.py [SUFFIX [half]]   SUFFIX of the runs (y: run_stages.sh, u: original scheme); half: the runs with half the time step
#        score_bubble.py ref               the two calculations alone
import os
import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True)
F='t r c u v w zt zr zc zu zv zw'.split(); J,K=75,275; a0=330.; g=9.8066; H=30000.; zg=np.arange(0,H+1,500.); amp=.02
rms=lambda x:float(np.sqrt((np.asarray(x)**2).mean())); shape=lambda z:amp*np.exp(-np.log(2)/9*((z-2000)/500)**2/.5)
def model(times,T0,rb,dz=50.):
    """A: equations of the wave solver in one column, linear: du/dt = -a0^2 T/(1+rb) dr/dz + g t/T, dr/dt = -(1+rb) du/dz - u drb/dz, dt/dt = -u dT/dz (T, t in units of 273.15 K)."""
    zc=np.arange(dz/2,H,dz); ze=np.arange(0,H+1,dz); f=np.interp; T,B=f(zc,zg,T0),1+f(zc,zg,rb); Te,Be=f(ze,zg,T0),1+f(ze,zg,rb)
    dT,dB=np.gradient(T,dz),np.gradient(B,dz); t=T*shape(zc); r=0*t; u=0*ze; h=.02; out={}
    def acc(r,t):
        a=np.zeros_like(ze); a[1:-1]=(-a0**2*(Te/Be)[1:-1]*np.diff(r)/dz+g*((t/T)[1:]+(t/T)[:-1])/2); return a
    for n in range(1,int(round(max(times)/h))+1):
        u=u+h*acc(r,t); u[-1]=u[-2]; um=(u[1:]+u[:-1])/2; r=r-h*(B*np.diff(u)/dz+um*dB); t=t-h*um*dT
        for x in times:
            if abs(n*h-x)<=h/2: out[x]=(f(zg,ze,u-h/2*acc(r,t)),f(zg,zc,r),f(zg,zc,t/T))
    return out
def gas(times,T0):
    """B: true gas, bubble at normal pressure (score_buoy.column) up to 30 km."""
    import score_buoy as Y; Y.L=H; Y.zg=zg; return {k:v[1] for k,v in Y.column(times,T0,amp,'warm').items()}
tm=(6.06,12.12)
if __name__=='__main__':
    if sys.argv[1:]==['ref']:                                          # references alone, standard atmosphere
        T0=(np.maximum(300-5.6*zg/1000,216))/273.15; A=model(tm,T0,0*zg); A2=model(tm,T0,0*zg,25.); C=gas(tm,T0)
        for x in tm: print('%.1f s A'%x,np.round(A[x][0][:24],3)); print('      B',np.round(C[x][:24],3)); print('   half the cell size changes A by %.3f; A against B %.3f'%(rms(A2[x][0]-A[x][0])/rms(A[x][0]),rms((A[x][0]-C[x])[1:60])/rms(C[x][1:60])))
        sys.exit()
    v=sys.argv[1:]; X=v[0] if v else ''; Hf=v[1:]==['half']; X+='h' if Hf else ''
    P='output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'
    def load(run,n): a=np.memmap(P%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); return dict(zip(F,a))
    ok=lambda v,l:'%.3f (%.2f) %s'%(v,l,'ok' if v<=l else 'MISSED'); s=slice(1,60); box=np.s_[1:60,60:91,260:291]
    m=2 if Hf else 1; c=load('wbc'+X,50*m); T0,rb=np.array(c['t'][:,J,K]),np.array(c['r'][:,J,K]); A=model(tm,T0,rb); C=gas(tm,T0)
    for n,x in zip((50,100),tm):
        q,c=load('wbb'+X,n*m),load('wbc'+X,n*m); k=load('wbn'+X,n) if os.path.exists(P%('wbn'+X,n)) else None; sm=X=='' and os.path.exists(P%('wbs',n)); e,e0=(load('wbs',n),load('wbt',n)) if sm else (q,c)
        fin=all(np.isfinite(q[y]).all() for y in F); b=int((q['t']>9.9).sum()+(q['t']<.11).sum()+(q['r']<-.49).sum()+(q['r']>9.9).sum()+sum((abs(q[y])>4.99).sum() for y in'uvw')+sum((abs(q[y])>=1-1e-9).sum() for y in F[6:]))
        u=(q['u']-c['u'])[:,J,K]*a0; r=(q['r']-c['r'])[:,J,K]; us=(e['u']-e0['u'])[:,J,K]*a0; t=((q['t']-c['t'])/c['t'])[:,J,K]
        print('%.1f s, every 500 m from the ground\n   u model'%x,np.round(u[:24],3)); print('   u A    ',np.round(A[x][0][:24],3)); print('   u B    ',np.round(C[x][:24],3))
        if sm: print('   smooth ',np.round(us[:24],3))
        print('   r*1000 model',np.round(1e3*r[:16],2)); print('   r*1000 A    ',np.round(1e3*A[x][1][:16],2)); print('   warmth %% model %.3f A %.3f'%(100*t.max(),100*A[x][2].max()))
        print('1. finite',fin,'cells at a bound',b,'ok' if fin and b==0 else 'MISSED'); print('2. wind against A',ok(rms((u-A[x][0])[s])/rms(A[x][0][s]),.10),' slope %.3f'%((u*A[x][0])[s].sum()/(A[x][0]**2)[s].sum()))
        print('3. r against A',ok(rms((r-A[x][1])[s])/rms(A[x][1][s]),.15))
        if n==50 and k: print('4. fastest wind without / with buoyancy',ok(float(abs((k['u']-c['u'])[box]).max()/abs((q['u']-c['u'])[box]).max()),.05))
        print('5. wind against B',ok(rms((u-C[x])[s])/rms(C[x][s]),.25),' slope %.3f'%((u*C[x])[s].sum()/(C[x]**2)[s].sum()))
        if sm: print('   smoothing: slope %.3f of the run without'%((us*u)[s].sum()/(u**2)[s].sum()))
