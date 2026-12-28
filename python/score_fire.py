# Score run_fire.sh against the separate one-dimensional calculation with gravity.
# RUN and CTRL name another set of runs and its control without pulse (run_top.sh: RUN=st CTRL=stc, calm air above the top).
import numpy as np,re,os
import score_buoy as B,score_imp as I,score_weak as W,score_smooth as Q
from score_weak import J,K,a0,rms
np.set_printoptions(linewidth=200,suppress=True)
X=os.environ.get('RUN','sf'); N=os.environ.get('CTRL','sbc'); TOP='copy' if X=='sf' else 'calm'; B.L=1000.*float(os.environ.get('TOPKM','20'))     # height of the top
tm={50:6.06,100:12.12,150:18.18,200:24.24,250:30.3}; s=slice(1,40)
A=float(re.search(r'<pulse_strength>([^<]*)<',open('config_%s1.xml'%X).read()).group(1))
c0=I.load(N,50); T0=c0['t'][:,J,K]; s0=I.load(X+'0',1); E=B.column(tuple(tm.values()),T0,A,'hot',dz=25.,top=TOP); E0=B.column((.1212,),T0,A,'hot',dz=25.,top=TOP)[.1212]
rm=I.rm; th=np.radians(np.arange(181.)); h=np.radians(.5); sc=(np.cos(np.maximum(th-h,0))-np.cos(np.minimum(th+h,np.pi)))[None,:,None]; half=np.where(np.arange(41)==0,.5,1); vol=rm**2*sc*half[:,None,None]
rb=np.stack([B.background(c0['t'][:,j,K],B.zg)[0] for j in range(181)],1); rb=(rb/rb[0:1]*(c0['t'][0:1,90,K]/c0['t'][0,:,K][None]))[:,:,None]
f=np.linspace(0,20000,8001); F=lambda y:np.interp(f,B.zg,y); rbf=B.background(T0,f)[0]; cum=lambda y:np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(f))])
q0=F(s0['c'][:,J,K])/(rbf*F(E0[2])); M0=cum(rbf*F(E0[2])); H=lambda y:(y*half*B.zg).sum()/(y*half).sum()/1000
d2=(np.arange(-15,16)[:,None]**2+np.arange(-15,16)[None]**2); un,inv=np.unique(d2,return_inverse=True); inv=inv.reshape(d2.shape); amp=A*np.exp(-np.log(2)/9*un/.5)
side={x:np.zeros((2,len(un),41)) for x in tm.values()}
for i,a in enumerate(amp):
    e=B.column(tuple(tm.values()),T0,a,'hot',top=TOP) if a>1e-3 else None
    for x in tm.values(): side[x][0,i],side[x][1,i]=(e[x][2],e[x][1]) if e else (1.,0.)
def noise(d): d=d[3:38]; n=rms(d-d.mean()); return max(rms((2*y[1:-1]-y[:-2]-y[2:])/4) for y in(np.moveaxis(d,1,0),np.moveaxis(d,2,0)))/n
box=np.s_[:,60:91,260:291]; reg=np.s_[:,65:86,265:286]
def whole(n):   # air mass of the pulse region and dust over all levels, change as a share of the start
    q,b=I.load(X+'1',n,None),I.load(N,n,None); m=len(q['r']); Z=500.*np.arange(m); r=np.stack([B.background(c0['t'][:,j,K],Z)[0] for j in range(181)],1); r=(r/r[0:1]*(c0['t'][0:1,90,K]/c0['t'][0,:,K][None]))[:,:,None]
    V=(6371000./20000+.025*np.arange(m))[:,None,None]**2*sc*np.where(np.arange(m)==0,.5,1)[:,None,None]; return ((r*(q['r']-b['r']))[...,:-1]*V)[reg].sum()/((r*(1+b['r']))[...,:-1]*V)[reg].sum(),(q['c'][...,:-1]*V).sum()/(s0['c'][...,:-1]*vol).sum()-1
if __name__=='__main__':
    dust0=(s0['c'][...,:-1]*vol).sum(); air0=((rb*(1+c0['r']))[...,:-1]*vol)[reg].sum()
    for n,t in tm.items():
        lim=n in(100,250); ok=lambda v,l:'%.3f%s'%(v,'' if v<=l or not lim else ' MISSED')
        b=I.load(N,n); q=I.load(X+'1',n); rr=(1+q['r'])/(1+b['r']); tt=q['t']/b['t']; p=(rr*tt-1)[:,J,K]; u=((q['u']-b['u'])*a0)[:,J,K]; te=((q['t']-b['t'])*273.15)[:,J,K]
        P,U,R=E[t]; Tc=(T0*(1+P)/R-T0)*273.15; rho=rbf*F(R); cf=np.interp(cum(rho),M0,q0)*rho; cr=np.array([cf[(f>=z-250)&(f<=z+250)].mean() for z in B.zg]); c=q['c'][:,J,K]; e=lambda a,r:rms((a-r)[s])/rms(r[s])
        print('%.1f s p %s u %s T %s | peak p %s (x%.2f, calc. x%.2f) hottest %s (%.0f C, calc. %.0f C) | dust %s, height %.2f km (calc. %.2f) %s | noise r %s u %s | far u %s'%(t,ok(e(p,P),.25),ok(e(u,U),.25),ok(e(te,Tc),.25),ok(abs(p[s].max()/P[s].max()-1),.25),1+p[s].max(),1+P[s].max(),ok(abs(te[s].max()/Tc[s].max()-1),.15),(q['t'][s,J,K]).max()*273.15-273.15,((T0*(1+P)/R)[s]).max()*273.15-273.15,ok(rms(c-cr)/rms(cr),.25),H(c),H(cr),ok(abs(H(c)/H(cr)-1),.10),ok(noise((rr-1)[box])-noise(side[t][0].T[:,inv]-1),.05),ok(noise(((q['u']-b['u'])*a0)[box])-noise(side[t][1].T[:,inv]),.05),ok(Q.R(q['u'][1:40][:,Q.far])*330,.1)))
        dm=((rb*(q['r']-b['r']))[...,:-1]*vol)[reg].sum()/air0; dm,dd=(dm,(q['c'][...,:-1]*vol).sum()/dust0-1) if B.L==20000 else whole(n); print('    7. air',ok(abs(dm),1e-4),'dust',ok(abs(dd),1e-3)); print('    mass %.6f of the column mass, dust %.6f, lowest density x%.3f, u %.0f..%.0f m/s (calc. %.0f..%.0f)'%(((rb*(q['r']-b['r']))[...,:-1]*vol)[reg].sum()/air0,(q['c'][...,:-1]*vol).sum()/dust0-1,rr.min(),u.min(),u.max(),U.min(),U.max()))
        if lim:
            for nm,x,y in(('p',1+p,1+P),('u',u,U),('T excess',te,Tc),('dust',c,cr)): print('   %-8s model'%nm,np.round(x[:40:2],2 if nm in('p','dust') else 0)); print('            calc.',np.round(y[:40:2],2 if nm in('p','dust') else 0))
    b=I.load(N,100); x=(I.load(X+'1',100)['u']-b['u'])[W.box]; y=(I.load(X+'1h',200)['u']-b['u'])[W.box]; lim=True; print('half step %.4f'%(rms(x-y)/rms(x)))
    print('repaired cells:',{r:re.findall(r'(\d+) cells repaired so far',open('run_%s.log'%r,errors='replace').read())[-1] for r in(X+'1',X+'1h')})
