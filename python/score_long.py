# Score run_long.sh from the restart files.
import numpy as np,os
import score_dt as S,score_imp as I
la=np.radians(90-np.arange(181))[:,None]; lo=np.radians(np.arange(361))[None]; b,l=np.radians(15),np.radians(275)
ang=np.degrees(np.arccos(np.clip(np.sin(la)*np.sin(b)+np.cos(la)*np.cos(b)*np.cos(lo-l),-1,1))); far=ang>15; W=np.cos(la)*np.ones((1,361))
first=None; R=lambda a:float(np.sqrt((a**2).mean()))
for n in(1000,2000,3000,4000,5000):
    if not os.path.exists(I.P%('long10',n)): continue
    q=I.load('long10',n); r,t,c=q['r'],q['t'],q['c'][1:40]; g=float((r[1:40].mean(0)*W).sum()/W.sum()); first=g if first is None else first
    dr=np.abs(r-np.median(r[...,:-1],-1,keepdims=True))[1:40].max(0); hot=(t-np.median(t[...,:-1],-1,keepdims=True))[1:40]*273.15; D=c>.01*c.max()
    mm=(q['zr']-I.implied(q))[2:39][:,~far]
    print('%3.0f s hottest %6.1f C | bounds T/r %d wind %d rates %d | far r min %.4f, u rms %.4f m/s | global r change %+.5f | rate mismatch near %.4f'%(n*.1212,t.max()*273.15-273.15,*S.capped(q),r[:,far].min(),R(q['u'][1:40][:,far])*330,g-first,R(mm)))
    print('      near: r %.3f..%.3f, u %.1f..%.1f m/s, density wave > 0.01 out to %.1f deg, dust (1 %% of max) %.1f deg, top %.1f km, > 100 C hotter to %.1f deg | jet rms %.2f m/s'%(r[:,~far].min(),r[:,~far].max(),q['u'].min()*330,q['u'].max()*330,ang[dr>.01].max() if (dr>.01).any() else 0,ang[D.any(0)].max(),(np.nonzero(D.any((1,2)))[0].max()+1)*.5,ang[(hot>100).any(0)].max() if (hot>100).any() else 0,R(q['w'])*330))
