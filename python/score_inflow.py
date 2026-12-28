# Score run_inflow.sh: the 10-minute fireball run against the calculation in height and distance.
import os; os.environ.setdefault('RUN10','top10')
import numpy as np
import score_buoy as B,score_imp as I,score_fire10 as S,calc_inflow as C
from score_weak import J,K,rms
np.set_printoptions(linewidth=190,suppress=True)
ok=lambda v,l:'%.3f%s'%(v,'' if v<=l else ' MISSED'); D=np.arange(-6,7); kap=C.kap; s=slice(1,40); rel=lambda a,b:rms(a-b)/rms(b)
def load(n): return dict(np.load('output_inflow/%s.npz'%n))
def cells(c,t):
    """Averages over the model's cells: density and pressure against normal, temperature change, winds."""
    U=c['t%d'%t]; dz=float(c['dz']); nc=int(c['nc']); z=c['z']; e=(np.arange(16)+.5)/16-.5
    if nc==1: e=np.zeros(1)
    y=(D[:,None]+e)[:,:,None,None]; x=(D[:,None]+e)[None,None]; r=np.hypot(y,x)*nc; i=np.clip(r.astype(int),0,U.shape[2]-2); f=r-i
    at=lambda a:a[:,i]*(1-f)+a[:,i+1]*f; hor=lambda a:a.mean((2,4)); V=lambda a:np.stack([a[abs(z-h)<250].mean(0) for h in B.zg])
    rn=np.maximum(r,1e-9)/nc; rho,E,uz,ur=[at(a) for a in(U[0],U[3],U[1],U[2])]
    p=(kap-1)*(U[3]-.5*(U[1]**2+U[2]**2)/U[0]); R,P=V(hor(rho)),V(hor(at(p))); rb,pb=V(c['rb'][:,None])[:,:,None],V(c['pb'][:,None])[:,:,None]; q,w=R/rb,P/pb
    return dict(r=q,p=w,T=c['T0'][:,None,None]*(w/q-1)*273.15,u=V(hor(uz))/R,v=V(hor(ur*y/rn))/R,w=V(hor(ur*x/rn))/R)
def model(n):
    q=I.load(S.X,n); g=np.s_[:,J-6:J+7,K-6:K+7]; md=S.med; p=(1+q['r'])*q['t']
    return dict(r=((1+q['r'])/(1+md(q['r'])))[g],p=(p/md(p))[g],T=((q['t']-md(q['t']))*273.15)[g],u=((q['u']-md(q['u']))*330)[g],v=((q['v']-md(q['v']))*330)[g],w=((q['w']-md(q['w']))*330)[g]),(q['c'][...,:-1]*S.vol).sum()/S.d0
side=lambda q:np.stack([q['v'],q['w']])[:,s]
def noise(a): d=a[3:38]; n=rms(d-d.mean()); return max(rms((2*e[1:-1]-e[:-2]-e[2:])/4) for e in(np.moveaxis(d,1,0),np.moveaxis(d,2,0)))/n
if __name__=='__main__':
    c={n:load(n) for n in('ref','fine','high','cell','wide')}; w=c['wide']; U=w['t30']; Q=B.column((30.3,),w['T0'],C.A,'hot',dz=25.,top='calm')[30.3]
    u=np.interp(B.zg,w['z'],U[1,:,0]/U[0,:,0]); p=np.interp(B.zg,w['z'],(kap-1)*(U[3]-.5*(U[1]**2+U[2]**2)/U[0])[:,0]/w['pb'])-1; print('A. wide against the single column at 30 s: wind',ok(rel(u[s],Q[1][s]),.05),'pressure',ok(rel(p[s],Q[0][s]),.05))
    wt=lambda a,q:(a*S.half[:,0,0]*q['rb_']).sum()/(S.half[:,0,0]*q['rb_']).sum(); rbz=np.interp(B.zg,w['z'],w['rb'])
    for n,t in((1000,121),(2000,242),(3000,364),(4000,485),(5000,606)):
        q={k:cells(c[k],t) for k in('ref','fine','high','cell')}; m,dust=model(n); a=lambda x:(x['r'][:,6,6]*S.half[:,0,0]*rbz).sum()/(S.half[:,0,0]*rbz).sum()
        dl={k:float((c[k]['t%d'%t][4]*c[k]['vol']).sum()/(c[k]['c0']*c[k]['vol']).sum()) for k in q}
        print('%d s  B. sideways wind, fine %s high %s'%(t,ok(rel(side(q['fine']),side(q['ref'])),.10),ok(rel(side(q['high']),side(q['ref'])),.10)))
        for k in('ref','cell'):
            x=q[k]; g=ok if k=='ref' else(lambda v,l:'%.3f'%v); mx=lambda y:abs(side(y)).max()
            print('   against %-4s sideways %s max %s (%.0f, calc. %.0f m/s) | p %s T %s | upward wind %.3f | air %.3f (calc. %.3f) %s | 2 km row %s | noise %.3f (calc. %.3f) %s | dust left %.3f (calc. %.3f) %s'%(k,g(rel(side(m),side(x)),.25),g(abs(mx(m)/mx(x)-1),.25),mx(m),mx(x),g(rel(m['p'][s]-1,x['p'][s]-1),.25),g(rel(m['T'][s],x['T'][s]),.25),rel(m['u'][s],x['u'][s]),a(m),a(x),g(abs(a(m)-a(x)),.05),g(rel(m['T'][4,6],x['T'][4,6]),.25),noise(m['T']),noise(x['T']),g(noise(m['T'])-noise(x['T']),.05),dust,dl[k],g(abs(dust-dl[k]),.03) if t==606 else ''))
        if t in(121,364,606):
            for h in(4,9,20):
                for nm in('w','T'): print('   %4.1f km %s model %s\n             ref   %s\n             cell  %s'%(h*.5,nm,*(np.round(x[nm][h,6]) for x in(m,q['ref'],q['cell']))))
            print('   ground pressure at the centre: model x%.2f, ref x%.2f, cell x%.2f | hottest %.0f / %.0f / %.0f C above normal'%(m['p'][0,6,6],q['ref']['p'][0,6,6],q['cell']['p'][0,6,6],m['T'].max(),q['ref']['T'].max(),q['cell']['T'].max()))
