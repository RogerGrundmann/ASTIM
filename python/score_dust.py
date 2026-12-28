# Score run_dust.sh: dust totals and the column against the separate calculation of score_buoy.py.
import numpy as np
import score_buoy as B,score_imp as I,score_weak as W
from score_weak import J,K,rms
np.set_printoptions(linewidth=190,suppress=True)
ok=lambda v,l:'%.4f%s'%(v,'' if v<=l else ' MISSED')
tm={50:6.06,100:12.12,150:18.18,200:24.24,250:30.3}
rm=I.rm; th=np.radians(np.arange(181.)); h=np.radians(.5); sc=(np.cos(np.maximum(th-h,0))-np.cos(np.minimum(th+h,np.pi)))[None,:,None]
half=np.where(np.arange(41)==0,.5,1); vol=rm**2*sc*half[:,None,None]
c0=I.load('sbc',50); T0=c0['t'][:,J,K]; s0=I.load('sd0',1); E=B.column(tuple(tm.values()),T0,.85,'shock',dz=25.); E0=B.column((.1212,),T0,.85,'shock',dz=25.)[.1212]
rb=np.stack([B.background(c0['t'][:,j,K],B.zg)[0] for j in range(181)],1); rb=(rb/rb[0:1]*(c0['t'][0:1,90,K]/c0['t'][0,:,K][None]))[:,:,None]
tot=lambda q:float((q['c'][...,:-1]*vol).sum()); m0=tot(s0); smax=(s0['c']/(rb*(1+s0['r']))).max()
x=np.arange(-20,21); wid=lambda c:(lambda y:(y*x**2).sum()/y.sum()-((y*x).sum()/y.sum())**2)((c[:,55:96]*half[:,None,None]).sum((0,1))[K+x])
f=np.linspace(0,20000,8001); F=lambda y:np.interp(f,B.zg,y); rbf=B.background(T0,f)[0]; cum=lambda y:np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(f))])
q0=F(s0['c'][:,J,K])/(rbf*F(E0[2])); M0=cum(rbf*F(E0[2]))
for n,t in tm.items():
    q=I.load('sd1',n); rho=rbf*F(E[t][2]); cf=np.interp(cum(rho),M0,q0)*rho      # dust per air mass moves with the mass coordinate
    # cell means of the reference on the model's levels
    r=np.array([cf[(f>=z-250)&(f<=z+250)].mean() for z in B.zg]); c=q['c'][:,J,K]; H=lambda y:(y*half*B.zg).sum()/(y*half).sum()/1000
    lim=n in(100,250); g=ok if lim else(lambda v,l:'%.4f'%v)
    print('%.1f s total change %s | column %s, mean height %.2f km (calc. %.2f) %s | min %.1e, dust per air mass max/start %.4f | width^2 change %s'%(t,ok(abs(tot(q)/m0-1),.001),g(rms(c-r)/rms(r),.25),H(c),H(r),g(abs(H(c)/H(r)-1),.10),q['c'].min(),(q['c']/(rb*(1+q['r']))).max()/smax,ok(abs(wid(q['c'])-wid(s0['c'])),.1)))
    if lim: print('   model',np.round(c[:22],3)); print('   calc.',np.round(r[:22],3))
print('   start',np.round(s0['c'][:22,J,K],3))
a,b,z=I.load('sd1',250),I.load('sb1',250),I.load('sd1',200); rock=(a['r']==z['r'])&(a['t']==z['t'])      # rock cells never change; their wind is only for display
print('air unchanged:',{k:bool((a[k]==b[k])[~rock].all()) for k in 'truvw'},'cells compared %d'%(~rock).sum())
a,b=I.load('sd1',100)['c'][W.box],I.load('sd1h',200)['c'][W.box]; print('half step:',ok(rms(a-b)/rms(a),.10))
