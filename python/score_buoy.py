# Score run_buoy.sh against a separate one-dimensional calculation with gravity.
import numpy as np,re
import score_imp as I,score_weak as W,score_smooth as Q
from score_weak import J,K,a0,rms
np.set_printoptions(linewidth=190,suppress=True)
kap=1.4; L=20000.; zg=np.arange(0,L+1,500.); c=a0**2/kap; g=9.8066*c/(287.1*273.15)   # the model's a_0 is 0.4 % off the speed of sound
def background(T0,z):
    zz=np.linspace(0,L,4001); T=np.interp(zz,zg,T0); f=g/(c*T); lp=-np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(zz))]); T=np.interp(z,zg,T0)
    p=c*np.exp(np.interp(z,zz,lp)); return p/(c*T),p,T
def column(times,T0,amp,kind,dz=50.,top='copy'):
    """True density, gravity, closed ground, open lid; kind 'shock' (compressed), 'warm' (normal pressure) or 'hot' (normal density); top 'copy' (of the air below) or 'calm' (normal air)."""
    z=np.arange(dz/2,L,dz); rb,pb,T=background(T0,z); x=amp*np.exp(-np.log(2)/9*((z-2000)/500)**2/.5)
    rho,p={'shock':(rb*(1+x)**2.5,pb*(1+x)**3.5),'warm':(rb/(1+x),pb*1.),'hot':(rb*1.,pb*(1+x))}[kind]
    U=np.stack([rho,0*rho,p/(kap-1)]); t=0; out={}
    prim=lambda U:np.stack([U[0],U[1]/U[0],(kap-1)*(U[2]-.5*U[1]**2/U[0])])
    def rhs(U,b=None):
        V=prim(U); q=np.stack([V[0]/rb,V[1],V[2]/pb]); g=q[:,-1:] if top=='copy' else np.array([[1.],[0.],[1.]]); G=np.concatenate([q[:,1::-1],q,g,g],1); G[1,:2]*=-1
        a=np.diff(G,axis=1); s=np.where(a[:,1:]*a[:,:-1]>0,np.sign(a[:,1:])*np.minimum(np.minimum(2*abs(a[:,1:]),2*abs(a[:,:-1])),abs(a[:,1:]+a[:,:-1])/2),0)
        m=G[:,1:-1]; l,r=(m+s/2)[:,:-1].copy(),(m-s/2)[:,1:].copy(); rf,pf,_=background(T0,np.arange(0,L+1,dz))
        for y in(l,r): y[0]*=rf; y[2]*=pf
        def F(V): E=V[2]/(kap-1)+.5*V[0]*V[1]**2; return np.stack([V[0],V[0]*V[1],E]),np.stack([V[0]*V[1],V[0]*V[1]**2+V[2],V[1]*(E+V[2])]),np.sqrt(kap*V[2]/V[0])
        ul,fl,cl=F(l); ur,fr,cr=F(r); sl=np.minimum(np.minimum(l[1]-cl,r[1]-cr),0); sr=np.maximum(np.maximum(l[1]+cl,r[1]+cr),0)
        f=(sr*fl-sl*fr+sl*sr*(ur-ul))/(sr-sl); ge=-np.diff(pf)/dz/rb; d=-np.diff(f,axis=1)/dz; d[1]-=V[0]*ge; d[2]-=V[0]*V[1]*ge; return d
    for x_ in sorted(times):
        while t<x_-1e-9:
            V=prim(U); h=min(.4*dz/(abs(V[1])+np.sqrt(kap*V[2]/V[0])).max(),x_-t); a=U+h*rhs(U); U=.5*(U+a+h*rhs(a)); t+=h
        V=prim(U); out[x_]=tuple(np.interp(zg,z,q) for q in(V[2]/pb-1,V[1],V[0]/rb))
    return out
ok=lambda v,l:'%.3f%s'%(v,'' if v<=l else ' MISSED')
if __name__=='__main__':
    tm=(6.06,12.12,18.18,24.24,30.3); s=slice(1,40); c0=I.load('sbc',50); T0=c0['t'][:,J,K]; E=column(tm,T0,.85,'shock'); Ew=column((6.06,12.12),T0,.02,'warm')
    rm=I.rm; th=np.radians(np.arange(181.)); h=np.radians(.5); sc=(np.cos(np.maximum(th-h,0))-np.cos(np.minimum(th+h,np.pi)))[None,:,None]
    rbg=np.stack([background(c0['t'][:,j,K],zg)[0] for j in range(181)],1); rbg=rbg/rbg[0:1]*(c0['t'][0:1,90,K]/c0['t'][0,:,K][None])
    vol=rm**2*sc*np.where(np.arange(41)==0,.5,1)[:,None,None]*rbg[:,:,None]; mass=[]
    for n,x in zip((50,100,150,200,250),tm):
        b=I.load('sbc',n); q=I.load('sb1',n); p=(1+q['r'])*q['t']/((1+b['r'])*b['t'])-1; u=(q['u']-b['u'])*a0; pr,ur,rr=E[x]; pm,um=p[:,J,K],u[:,J,K]; mass.append(((q['r']-b['r'])[...,:-1]*vol).sum())
        print('%.1f s p %s u %s peak %s (x%.2f, calculated x%.2f) | far u %s | u %.0f..%.0f (calc. %.0f..%.0f), rho x%.2f..%.2f, T max %.0f C'%(x,ok(rms((pm-pr)[s])/rms(pr[s]),.25),ok(rms((um-ur)[s])/rms(ur[s]),.25),ok(abs(pm[s].max()/pr[s].max()-1),.25),1+pm[s].max(),1+pr[s].max(),ok(Q.R(q['u'][1:40][:,Q.far])*330,.1),u.min(),u.max(),ur.min(),ur.max(),((1+q['r'])/(1+b['r'])).min(),((1+q['r'])/(1+b['r'])).max(),q['t'].max()*273.15-273.15))
        if n in(100,250): print('   p model',np.round(1+pm[::2],2)); print('   p calc.',np.round(1+pr[::2],2)); print('   u model',np.round(um[::2])); print('   u calc.',np.round(ur[::2]))
        print('   no pulse: rms u %s m/s, r min %.4f'%(ok(Q.R(b['u'][1:40])*330,.1),b['r'].min()))
    b=I.load('sbc',100); a=(I.load('sb1',100)['u']-b['u'])[W.box]; d=(I.load('sb1h',200)['u']-b['u'])[W.box]; print('half step:',ok(rms(a-d)/rms(a),.10))
    for n,x in((50,6.06),(100,12.12)):
        u=(I.load('sbw',n)['u']-I.load('sbc',n)['u'])[:,J,K]*a0; f=Ew[x][1]; print('warm air %.1f s:'%x,ok(rms((u-f)[s])/rms(f[s]),.25)); print('   model',np.round(u[:26],3)); print('   calc.',np.round(f[:26],3))
    v=abs((I.load('swn',50)['u']-I.load('shc',50)['u'])[W.box]).max()*a0; w=abs((I.load('sbw',50)['u']-I.load('sbc',50)['u'])[W.box]).max()*a0; print('warm air without buoyancy %.3f m/s, with %.3f m/s:'%(v,w),ok(v/w,.10))
    print('mass of the pulse, change since 6.1 s:',' '.join(ok(abs(x/mass[0]-1),.01) for x in mass[1:])); print('repaired cells:',{r:re.findall(r'(\d+) cells repaired so far',open('run_%s.log'%r,errors='replace').read())[-1] for r in('sb1','sb1h','sbc','sbw','swn')})
