# Score run_blast.sh against a separate one-dimensional shock calculation.
import numpy as np,os,sys
import score_imp as I,score_weak as W,score_smooth as Q
from score_weak import J,K,a0,rms
np.set_printoptions(linewidth=190,suppress=True)
kap=1.4; L=20000.
def start_wind(e,T0,z):
    # the model's start wind: 11 steps of 0.0606 s with density and temperature held, 500 m grid, smoothed once
    zg=np.arange(0,L+1,500.); x=.85*np.asarray(e)[:,None]*np.exp(-np.log(2)/9*((zg-2000)/500)**2/.5)[None]
    r=(1+x)**2.5; t=T0*(1+x); D=lambda a:np.pad((a[:,2:]-a[:,:-2])/1000,((0,0),(1,1))); f=-a0**2/kap*(t/r*D(r)+D(t-T0)); u=0*f
    for _ in range(11): u=u+.001*L/a0*(f-u*D(u))
    u[:,1:-1]+=.125*(u[:,2:]-2*u[:,1:-1]+u[:,:-2]); return np.array([np.interp(z,zg,q) for q in u])
def euler(times,T0,e,dz=50.,kick=True):
    """Finite volumes (MUSCL, HLL, conservative), columns e = sideways factor of the pulse.
    Density relative to the background, p = rho*T, force -(a0^2/kap)*(grad(p)/rho - grad(T0)), closed ends."""
    z=np.arange(dz/2,L,dz); zg=np.arange(0,L+1,500.); T=np.interp(z,zg,T0)[None]; S=a0**2/kap*np.interp(z,zg,np.gradient(T0,500.))[None]
    x=.85*np.asarray(e)[:,None]*np.exp(-np.log(2)/9*((z-2000)/500)**2/.5)[None]; c=a0**2/kap
    rho=(1+x)**2.5; p=c*rho*T*(1+x); u=start_wind(e,T0,z) if kick else 0*rho; U=np.stack([rho,rho*u,p/(kap-1)]); t=0; out={}
    def prim(U): r=np.maximum(U[0],1e-6); u=U[1]/r; return np.stack([r,u,np.maximum((kap-1)*(U[2]-.5*r*u*u),1e-3)])
    def rhs(U):
        V=prim(U); G=np.concatenate([V[...,1::-1],V,V[...,:-3:-1]],-1); G[1,:,:2]*=-1; G[1,:,-2:]*=-1
        a=np.diff(G,axis=-1); s=np.where(a[...,1:]*a[...,:-1]>0,np.sign(a[...,1:])*np.minimum(abs(a[...,1:]),abs(a[...,:-1])),0)
        m=G[...,1:-1]; l,r=(m+s/2)[...,:-1],(m-s/2)[...,1:]
        def F(V): E=V[2]/(kap-1)+.5*V[0]*V[1]**2; return np.stack([V[0],V[0]*V[1],E]),np.stack([V[0]*V[1],V[0]*V[1]**2+V[2],V[1]*(E+V[2])]),np.sqrt(kap*V[2]/V[0])
        ul,fl,cl=F(l); ur,fr,cr=F(r); sl=np.minimum(np.minimum(l[1]-cl,r[1]-cr),0); sr=np.maximum(np.maximum(l[1]+cl,r[1]+cr),0)
        f=(sr*fl-sl*fr+sl*sr*(ur-ul))/(sr-sl); d=-np.diff(f,axis=-1)/dz; d[1]+=V[0]*S; d[2]+=V[0]*V[1]*S; return d
    for x_ in sorted(times):
        while t<x_-1e-9:
            V=prim(U); h=min(.4*dz/(abs(V[1])+np.sqrt(kap*V[2]/V[0])).max(),x_-t); a=U+h*rhs(U); U=.5*(U+a+h*rhs(a)); t+=h
        V=prim(U); f=lambda y:np.array([np.interp(zg,z,q) for q in y]); out[x_]=(f(V[0]),f(V[1]),f(V[2]/V[0]/c))
    return out
if __name__=='__main__':
    c=I.load('xc1',100); T0=c['t'][:,J,K]; rb=c['r'][:,J,K]; tm=(6.06,12.12,18.18,24.24,30.3)
    d2=(np.arange(-15,16)[:,None]**2+np.arange(-15,16)[None]**2); un,inv=np.unique(d2,return_inverse=True); E=euler(tm,T0,np.exp(-np.log(2)/9*un/.5)); inv=inv.reshape(d2.shape)
    F={x:[q.T[:,inv] for q in E[x]] for x in tm}                # (41, 31, 31): density, wind, temperature
    def noise(d):
        d=d[3:38]; n=rms(d-d.mean()); return max(rms((2*e[1:-1]-e[:-2]-e[2:])/4) for e in(np.moveaxis(d,1,0),np.moveaxis(d,2,0)))/n
    ok=lambda v,l:'%.3f%s'%(v,'' if v<=l else ' MISSED')
    B=np.s_[:,60:91,260:291]
    new=len(sys.argv)>1; ref_c=c                            # any argument: score run_blast2.sh
    for run in(('kr0','kr50') if new else('ki0','ki50','ko0')):
        print('---',run,'(limits: bounds 0, p and u 0.25, peak 0.25, noise +0.05, far u 0.1)')
        for n,x in zip((50,100,150,200,250),tm):
            if not os.path.exists(I.P%(run,n)): print(n,'missing'); continue
            c=I.load('krc',n) if new else ref_c; q=I.load(run,n); rho=(1+q['r'])/(1+c['r']); p=(rho*q['t']/c['t']); u=(q['u']-c['u'])*a0; R,U,T=F[x]; P=R*T/T0[:,None,None]
            pm,um,pr,ur=p[:,J,K]-1,u[:,J,K],P[:,15,15]-1,U[:,15,15]; s=slice(1,40)
            nr,nu=noise((rho-1)[B])-noise(R-1),noise(u[B])-noise(U)
            print('%.1f s near bounds %d | p %s u %s peak %s (x%.2f, calculated x%.2f) | noise above calc. r %s u %s | far u %s | T %.0f..%.0f C (calc. max %.0f), rho x%.2f..%.2f (calc. %.2f..%.2f), u %.0f..%.0f m/s (calc. %.0f..%.0f)'%(x,W.near_bounds(q),ok(rms((pm-pr)[s])/rms(pr[s]),.25),ok(rms((um-ur)[s])/rms(ur[s]),.25),ok(abs(pm[s].max()/pr[s].max()-1),.25),1+pm[s].max(),1+pr[s].max(),ok(nr,.05),ok(nu,.05),ok(Q.R(q['u'][1:40][:,Q.far])*330,.1),q['t'].min()*273.15-273.15,q['t'].max()*273.15-273.15,T.max()*273.15-273.15,rho.min(),rho.max(),R.min(),R.max(),u.min(),u.max(),U.min(),U.max()))
            if n in(100,250): print('   p model',np.round(1+pm[:32],2)); print('   p calc.',np.round(1+pr[:32],2)); print('   u model',np.round(um[:32])); print('   u calc.',np.round(ur[:32]))
    a_,h_=('kr0','kr0h') if new else('ki0','ki0h'); c=I.load('krc',100) if new else ref_c
    if os.path.exists(I.P%(h_,200)):
        a=(I.load(a_,100)['u']-c['u'])[W.box]; b=(I.load(h_,200)['u']-c['u'])[W.box]; print('6. half step, 12.1 s:',ok(rms(a-b)/rms(a),.10),'(limit 0.10)')
    if new:
        for n in(50,250):
            q=I.load('krc',n); print('7. no pulse, %.1f s: near bounds %d, r min %.4f (limit -0.10), rms u %s m/s (limit 0.1), jet rms w %.3f m/s'%(n*.1212,W.near_bounds(q),q['r'].min(),ok(Q.R(q['u'][1:40])*330,.1),Q.R(q['w'][1:40])*330))
        f=W.ref((12.12,),T0,rb,cool=True)[12.12][0]; u=(I.load('krx',100)['u']-c['u'])[:,J,K]*a0; print('8. weak pulse, 12.1 s, wind against the calculation:',ok(rms((u-f)[1:40])/rms(f[1:40]),.15),'(limit 0.15)')
