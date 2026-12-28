# Score run_shock.sh against the one-dimensional shock calculation of score_blast.py.
import numpy as np,re
import score_blast as B,score_imp as I,score_weak as W,score_smooth as Q
from score_weak import J,K,a0,rms
np.set_printoptions(linewidth=190,suppress=True)
tm=(6.06,12.12,18.18,24.24,30.3); s=slice(1,40); box=np.s_[:,60:91,260:291]
ok=lambda v,l:'%.3f%s'%(v,'' if v<=l else ' MISSED')
def noise(d): d=d[3:38]; n=rms(d-d.mean()); return max(rms((2*e[1:-1]-e[:-2]-e[2:])/4) for e in(np.moveaxis(d,1,0),np.moveaxis(d,2,0)))/n
c=I.load('shc',50); T0=c['t'][:,J,K]
d2=(np.arange(-15,16)[:,None]**2+np.arange(-15,16)[None]**2); un,inv=np.unique(d2,return_inverse=True); inv=inv.reshape(d2.shape)
E=B.euler(tm,T0,np.exp(-np.log(2)/9*un/.5),kick=False); Ew=B.euler((12.12,),T0,[.02/.85],kick=False)[12.12]
# mass of the deviation, true cell volumes (ground level: half a cell)
rm=I.rm; th=np.radians(np.arange(181.)); h=np.radians(.5); sc=(np.cos(np.maximum(th-h,0))-np.cos(np.minimum(th+h,np.pi)))[None,:,None]; vol=rm**2*sc*np.where(np.arange(41)==0,.5,1)[:,None,None]
mass=[]
for n,x in zip((50,100,150,200,250),tm):
    c=I.load('shc',n); q=I.load('sh1',n); rho=(1+q['r'])/(1+c['r']); p=rho*q['t']/c['t']; u=(q['u']-c['u'])*a0; R,U,T=[f.T[:,inv] for f in E[x]]; P=R*T/T0[:,None,None]
    pm,um,pr,ur=p[:,J,K]-1,u[:,J,K],P[:,15,15]-1,U[:,15,15]; mass.append(((q['r']-c['r'])[...,:-1]*vol).sum())
    print('%.1f s near bounds %d | p %s u %s peak %s (x%.2f, calculated x%.2f) | noise above calc. r %s u %s | far u %s | T max %.0f C (calc. %.0f), rho x%.2f..%.2f (calc. %.2f..%.2f), u %.0f..%.0f (calc. %.0f..%.0f)'%(x,W.near_bounds(q),ok(rms((pm-pr)[s])/rms(pr[s]),.25),ok(rms((um-ur)[s])/rms(ur[s]),.25),ok(abs(pm[s].max()/pr[s].max()-1),.25),1+pm[s].max(),1+pr[s].max(),ok(noise((rho-1)[box])-noise(R-1),.05),ok(noise(u[box])-noise(U),.05),ok(Q.R(q['u'][1:40][:,Q.far])*330,.1),q['t'].max()*273.15-273.15,T.max()*273.15-273.15,rho.min(),rho.max(),R.min(),R.max(),u.min(),u.max(),U.min(),U.max()))
    if n in(100,250): print('   p model',np.round(1+pm[:32],2)); print('   p calc.',np.round(1+pr[:32],2)); print('   u model',np.round(um[:32])); print('   u calc.',np.round(ur[:32]))
    print('   no pulse: rms u %s m/s, r min %.4f, near bounds %d'%(ok(Q.R(c['u'][1:40])*330,.1),c['r'].min(),W.near_bounds(c)))
c=I.load('shc',100); a=(I.load('sh1',100)['u']-c['u'])[W.box]; b=(I.load('sh1h',200)['u']-c['u'])[W.box]; print('6. half step:',ok(rms(a-b)/rms(a),.10))
u=(I.load('shx',100)['u']-c['u'])[:,J,K]*a0; f=Ew[1][0]; print('8. weak pulse:',ok(rms((u-f)[s])/rms(f[s]),.15)); print('   model',np.round(u[:22],2)); print('   calc.',np.round(f[:22],2))
print('9. extra mass, change since 6.1 s:',' '.join(ok(abs(x/mass[0]-1),.01) for x in mass[1:])); print('repaired cells:',{r:re.findall(r'(\d+) cells repaired so far',open('run_%s.log'%r,errors='replace').read())[-1] for r in('sh1','sh1h','shc','shx')})
