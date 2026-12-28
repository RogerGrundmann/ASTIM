# Score run_high.sh: the 10-minute fireball run with the top at 60 km against calc_inflow.py ref60.
import os,sys,re; os.environ['RUN10']=os.environ.get('RUN10','hi10')
import numpy as np,score_buoy as B,score_imp as I,score_fire10 as S,score_smooth as Q,score_inflow as X,calc_inflow as C
from score_weak import J,K,rms
np.set_printoptions(linewidth=200,suppress=True)
ok=X.ok; rel=X.rel; s=X.s; kap=C.kap
if sys.argv[1:]==['start']:
    a,b=I.load('hi0',1),I.load('st0',1); x,y=I.load('st0',1),I.load('top10',5000); free=~((x['t']==y['t'])&(x['r']==y['r']))[:31]      # air cells: rock never changes, its wind is only for display
    print('S. equal to the 20 km model, 0 to 15 km, %d air cells:'%free.sum(),{k:bool((a[k][:31]==b[k][:31])[free].all()) for k in 'truvwc'},' levels',len(I.load('hi0',1,None)['r'])); sys.exit()
def calc(n,t):
    c=X.load(n); return X.cells(c,t),c
side=lambda q:np.hypot(q['v'],q['w'])[s]
c={n:X.load(n) for n in('ref60','high60','fine60','ref80','cell60','wide60')}
w=c['wide60']; U=w['t30']; B.L=60000.; Y=B.column((30.3,),w['T0'],C.A,'hot',dz=25.,top='calm')[30.3]
u=np.interp(B.zg,w['z'],U[1,:,0]/U[0,:,0]); p=np.interp(B.zg,w['z'],(kap-1)*(U[3]-.5*(U[1]**2+U[2]**2)/U[0])[:,0]/w['pb'])-1; print('C. wide60 against the single column at 30 s: wind',ok(rel(u[s],Y[1][s]),.05),'pressure',ok(rel(p[s],Y[0][s]),.05))
s0=I.load('hi0',1,None); m=len(s0['r']); Z=500.*np.arange(m); med=S.med; T=med(s0['t'][:41]); rb=np.stack([B.background(T[:,j,0],Z)[0] for j in range(181)],1); rb=(rb/rb[0:1]*(T[0:1,90,0]/T[0,:,0][None]))[:,:,None]
half=np.where(np.arange(m)==0,.5,1)[:,None,None]; vol=(6371000./20000+.025*np.arange(m))[:,None,None]**2*S.sc*half*np.ones((1,1,360)); air=lambda q:((rb*(1+q['r']))[...,:-1]*vol); A0=air(s0); d0=(s0['c'][...,:-1]*vol).sum(); far=S.far
F=[(n,round(n*.1212)) for n in range(500,5001,500)]; e=None; rbz=np.interp(B.zg,w['z'],w['rb']); hh=S.half[:,0,0]; col=lambda r:(r[:,6,6]*hh*rbz).sum()/(hh*rbz).sum()
f=I.load(S.X,1000); rock=((f['t']==s0['t'][:41])&(f['r']==s0['r'][:41])); g=np.s_[:,J-6:J+7,K-6:K+7]; free=~rock[g][s]
for n,t in F:
    if not os.path.exists(I.P%(S.X,n)): print(n,'missing'); continue
    q=I.load(S.X,n,None); a=air(q); d=(q['c'][...,:-1]*vol).sum()/d0-1; fu=np.sqrt((q['u'][1:][:,Q.far]**2).mean(1))*330; lim=n%1000==0; k_=ok if lim else(lambda v,l:'%.3f'%v)
    hz=(q['c']*half*Z[:,None,None]).sum()/(q['c']*half).sum()/1000; top=(1+q['r'][-1,J,K])*q['t'][-1,J,K]/med(q['t'])[-1,J,0]
    print('%d s | far u %s m/s (highest at %.1f km) r min %.3f%s | far air %s | all air %+.2e | dust %+.6f%s height %.2f km | at 60 km p x%.2f u %.0f m/s | above 20 km u %.0f..%.0f m/s, T %.0f..%.0f C'%(t,k_(fu.max(),.1),(fu.argmax()+1)*.5,q['r'][:,Q.far].min(),'' if q['r'][:,Q.far].min()>=-.1 else ' MISSED',k_(abs(a[:,far].sum()/A0[:,far].sum()-1),1e-4),a.sum()/A0.sum()-1,d,'' if -1e-3<=d<=1e-5 else ' MISSED',hz,top,q['u'][-1,J,K]*330,q['u'][41:].min()*330,q['u'][41:].max()*330,q['t'][41:].min()*273.15-273.15,q['t'][41:].max()*273.15-273.15))
    M,_=X.model(n); print('      model: air above the impact %.3f, ground pressure x%.2f, hottest %.0f C, sideways up to %.0f m/s'%(col(M['r']),M['p'][0,6,6],np.where(rock,0,q['t'][:41]).max()*273.15-273.15,side(M)[free].max()))
    if not lim: continue
    x={k:X.cells(c[k],t) for k in('ref60','high60','fine60','ref80','cell60')}; o=x['ref60']; v=lambda y:np.stack([y['v'],y['w']])[:,s]
    print('   A. half height %s half width %s  B. top at 80 km %s'%tuple(ok(rel(v(x[k]),v(o)),l) for k,l in(('high60',.10),('fine60',.10),('ref80',.15))))
    for k in('ref60','cell60'):
        y=x[k]; G=ok if k=='ref60' else(lambda v,l:'%.3f'%v); r=lambda b:rel(M[b][s][free]-(b=='p'),y[b][s][free]-(b=='p')); cz=c[k]; D=cz['t%d'%t][4]*cz['vol']; ch=(D*cz['z'][:,None]).sum()/D.sum()/1000; hm,hc=M['T'][s][free].max(),y['T'][s][free].max(); sv=np.sqrt((((v(M)-v(y))**2)[:,free]).mean()/((v(y)**2)[:,free]).mean())
        print('   against %-6s sideways %s max %s (calc. %.0f) | p %s T %s | upward %.3f | air %s (calc. %.3f), ground p calc. x%.2f | hottest %s (calc. %+.0f C) | dust height %s (calc. %.2f) | noise %s (calc. %.3f)'%(k,G(sv,.25),G(abs(side(M)[free].max()/side(y)[free].max()-1),.25),side(y)[free].max(),G(r('p'),.25),G(r('T'),.25),r('u'),G(abs(col(M['r'])-col(y['r'])),.10),col(y['r']),y['p'][0,6,6],G(abs(hm/hc-1),.15),hc,G(abs(hz/ch-1),.10),ch,G(X.noise(M['T'])-X.noise(y['T']),.05),X.noise(y['T'])))
L=open('run_%s.log'%S.X,errors='replace').read(); print('repaired cells:',re.findall(r'(\d+) cells repaired so far',L)[-1],' part steps, most in one step:',max(map(int,re.findall(r'ShockSolver: (\d+) part',L))))
