# Score run_smooth.sh from the restart files.
import numpy as np,os
import score_dt as S,score_imp as I
la=np.radians(90-np.arange(181))[:,None]; lo=np.radians(np.arange(361))[None]; b,l=np.radians(15),np.radians(275)
ang=np.degrees(np.arccos(np.clip(np.sin(la)*np.sin(b)+np.cos(la)*np.cos(b)*np.cos(lo-l),-1,1))); far=ang>25; W=np.cos(la)[None]; x=np.arange(-90,91)
R=lambda a:float(np.sqrt((a**2).mean()))
def noise(a):   # share of the shortest wave, largest of the three directions, 15 deg box
    a=a-np.median(a[...,:-1],-1,keepdims=True); d=a[3:38,60:91,260:291]; n=R(d-d.mean()); o=[]
    for ax in range(3):
        e=np.moveaxis(d,ax,0); o.append(R((2*e[1:-1]-e[:-2]-e[2:])/4)/n)
    return max(o)
def score(run,n):
    q=I.load(run,n); c=q['c'][1:40]; y=c[:,55:96].sum((0,1))[(275+x)%360]; m=(y*x).sum()/y.sum(); D=c>.01*c.max()
    return dict(width2=(y*x**2).sum()/y.sum()-m*m,dust=float((c[...,:-1]*W).sum()),T=q['t'].max()*273.15-273.15,cap=S.capped(q),nr=noise(q['r']),nu=noise(q['u']),
        rmin=q['r'][:,far].min(),uf=R(q['u'][1:40][:,far])*330,u=(q['u'].min()*330,q['u'].max()*330),r=(q['r'].min(),q['r'].max()),reach=ang[D.any(0)].max(),top=(np.nonzero(D.any((1,2)))[0].max()+1)*.5)
if __name__=='__main__':
    base={}
    for name,files in(('every 5',(('imp1',250),('long10',1000))),*((k,tuple((k,n) for n in(250,500,750,1000))) for k in('sm50','sm250','sm0'))):
        for run,n in files:
            if not os.path.exists(I.P%(run,n)): print(name,n,'missing'); continue
            s=score(run,n)
            if n==250: base[name]=s
            b_=base.get(name,s); print('%-8s %3.0f s hottest %6.1f C | bounds %d %d %d | dust width2 %6.2f (%+.2f), total %.2f, reach %.1f deg, top %.1f km | noise r %.3f u %.3f | far r min %.4f u %.4f | r %.3f..%.3f u %.1f..%.1f m/s'%(name,n*.1212,s['T'],*s['cap'],s['width2'],s['width2']-b_['width2'],s['dust']/b_['dust'],s['reach'],s['top'],s['nr'],s['nu'],s['rmin'],s['uf'],*s['r'],*s['u']))
