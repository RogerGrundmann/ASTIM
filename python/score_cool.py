# Score run_cool.sh from the restart files; the calculation is in score_weak.py.
import numpy as np
import score_imp as I,score_weak as W
from score_weak import J,K,a0,rms,box
np.set_printoptions(linewidth=170,suppress=True)
X={}; get=lambda r,n:X.setdefault((r,n),I.load(r,n)) if (r,n) not in X else X[r,n]
dif=lambda a,na,b,nb,k:get(a,na)[k]-get(b,nb)[k]
ok=lambda v,l:'%.3f (limit %.2f) %s'%(v,l,'met' if v<=l else 'MISSED')
c=get('xc1',100); T0=c['t'][:,J,K]; rb=c['r'][:,J,K]; R=W.ref((6.06,12.12,24.24),T0,rb,cool=True)
print('1. cells near bounds:',{r:W.near_bounds(get(r,n)) for r,n in(('xa1',200),('xa1h',200),('xb1',100),('xs1',100),('xs0',100))})
for n,x in((50,6.06),(100,12.12)):
    u=dif('xa1',n,'xc1',n,'u')[:,J,K]*a0; f=R[x][0]
    print('   %.1f s u m/s model'%x,np.round(u[:22],2)); print('         calculated ',np.round(f[:22],2),' rms diff %.3f'%(rms((u-f)[1:40])/rms(f[1:40])))
print('2.',ok(rms((u-f)[1:40])/rms(f[1:40]),.15))
g=get('xa1',200); q=R[24.24]; s=slice(2,7); rr=(g['r'][:,J,K]-rb)[s]; tt=(g['t'][:,J,K]-T0)[s]
print('   24.2 s, 1..3 km, share of the normal value: density model',np.round(rr/(1+rb[s]),4),'calculated',np.round(q[1][s]/(1+rb[s]),4)); print('      temperature model',np.round(tt/T0[s],4),'calculated',np.round(q[2][s]/T0[s],4))
print('3. density',ok(abs(rr.mean()/q[1][s].mean()-1),.10),' warmth',ok(abs(tt.mean()/q[2][s].mean()-1),.10))
m=lambda a,n,b:np.abs(dif(a,n,b,n,'u')[box]).max()*a0
print('4. fastest u xb1 %.3f, wb0 %.3f:'%(m('xb1',50,'xc1'),m('wb0',50,'wc0')),ok(m('xb1',50,'xc1')/m('wb0',50,'wc0'),.10))
for n in(50,100):
    a=dif('xs1',n,'xc1',n,'u'); b=dif('xs0',n,'wc0',n,'u'); print('   %.1f s sound pulse u, new'%(n*.1212),np.round(a[:22,J,K]*a0,2)); print('                      original',np.round(b[:22,J,K]*a0,2))
print('5.',ok(rms((a-b)[box])/rms(b[box]),.10))
f=dif('xa1',100,'xc1',100,'u')[box]; h=(get('xa1h',200)['u']-c['u'])[box]; print('6.',ok(rms(h-f)/rms(f),.10))
