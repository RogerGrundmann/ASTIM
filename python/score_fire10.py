# Score run_fire10.sh from the restart files.
import numpy as np,os,re
import score_buoy as B,score_imp as I,score_smooth as Q
from score_weak import J,K
np.set_printoptions(linewidth=190,suppress=True)
X=os.environ.get('RUN10','fire10'); X0='sf0' if X=='fire10' else 'st0'     # RUN10 names another run
med=lambda a:np.median(a[...,:-1],-1,keepdims=True); ok=lambda v,l:'%.4f%s'%(v,'' if v<=l else ' MISSED'); z=np.arange(41)*.5
rm=I.rm; th=np.radians(np.arange(181.)); h=np.radians(.5); sc=(np.cos(np.maximum(th-h,0))-np.cos(np.minimum(th+h,np.pi)))[None,:,None]; half=np.where(np.arange(41)==0,.5,1)[:,None,None]
s0=I.load(X0,1); T=med(s0['t']); rb=np.stack([B.background(T[:,j,0],B.zg)[0] for j in range(181)],1); rb=(rb/rb[0:1]*(T[0:1,90,0]/T[0,:,0][None]))[:,:,None]
vol=(rm**2*sc*half)*np.ones((1,1,360)); air=lambda q:((rb*(1+q['r']))[...,:-1]*vol); far=(Q.ang>15)[:,:-1]; x=np.arange(-20,21)
wid=lambda c:(lambda y:(y*x**2).sum()/y.sum()-((y*x).sum()/y.sum())**2)((c[:,55:96]*half).sum((0,1))[K+x])
def noise(a): d=(a-med(a))[3:38,60:91,260:291]; n=Q.R(d-d.mean()); return max(Q.R((2*e[1:-1]-e[:-2]-e[2:])/4) for e in(np.moveaxis(d,1,0),np.moveaxis(d,2,0)))/n
a0=air(s0); d0=(s0['c'][...,:-1]*vol).sum(); w0,n0=wid(s0['c']),noise(s0['t']); last=d0
if __name__=='__main__':
    e,b=I.load(X,max(n for n in range(500,5001,500) if os.path.exists(I.P%(X,n)))),s0; rock=(e['t']==b['t'])&(e['r']==b['r'])      # rock keeps its start values, which are only for display
    for n in(1000,2000,3000,4000,5000):
        if not os.path.exists(I.P%(X,n)): print(n,'missing'); continue
        q=I.load(X,n); a=air(q); d=(q['c'][...,:-1]*vol).sum(); te=(q['t']-med(q['t']))*273.15; tq=np.where(rock,0,q['t']); i,j,k=np.unravel_index(tq.argmax(),tq.shape); c=q['c']; hz=(c*half*z[:,None,None]).sum()/(c*half).sum(); D=c>.01*c.max()
        print('%.0f s hottest %.0f C at %.1f km%s | far u %s m/s, r min %.4f%s | far air %s | dust %+.6f%s | noise %s | width^2 %s'%(n*.1212,tq.max()*273.15-273.15,i*.5,' MISSED' if tq.max()*273.15-273.15>1005 else '',ok(Q.R(q['u'][1:40][:,Q.far])*330,.1),q['r'][:,Q.far].min(),'' if q['r'][:,Q.far].min()>=-.1 else ' MISSED',ok(abs(a[:,far].sum()/a0[:,far].sum()-1),1e-4),d/d0-1,'' if d<=last*(1+1e-6) and d>=d0*.999 else ' MISSED',ok(noise(q['t'])-n0,.05),ok(wid(c)-w0,3.3))); last=d
        col=a[:,J,K].sum()/a0[:,J,K].sum(); near=a[:,~far].sum()/a0[:,~far].sum()
        print('    air above the impact %.3f of the start, within 15 deg %.5f | dust: mean height %.2f km, top (1 %%) %.1f km, out to %.1f deg | wind u %.0f..%.0f, sideways up to %.0f m/s | jet rms %.2f m/s'%(col,near,hz,z[np.nonzero(D.any((1,2)))[0].max()],Q.ang[D.any(0)].max(),q['u'].min()*330,q['u'].max()*330,max(abs(q['v']-med(q['v'])).max(),abs(q['w']-med(q['w'])).max())*330,Q.R(med(q['w']))*330))
        print('    centre T excess, every km',np.round(te[::2,J,K]),' u',np.round(q['u'][::2,J,K]*330))
    print('repaired cells so far:',re.findall(r'(\d+) cells repaired so far',open('run_%s.log'%X,errors='replace').read())[-1],' steps',open('run_%s.log'%X,errors='replace').read().count('for one time step'))
