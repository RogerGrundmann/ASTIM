# Score run_cap.sh. Limits: see there. Slice measures (plume shape) from score_plumefrz.py, bounds and extremes from the restart files.
import numpy as np
exec(open('score_plumefrz.py').read().split('\nA={')[0])               # m(run,step)
F='t r c u v w zt zr zc zu zv zw'.split(); acc=330**2/20000            # stored wind rate 1 = 5.4 m/s2
def load(run,n):
    a=np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); return dict(zip(F,a))
ok=lambda b:'ok' if b else 'MISSED'; S={}
for run in('cap0','capb'):
    print('=== '+run); fin=True; nb=0; rate={}
    for n in(25,50,75,100):
        q=load(run,n); fin&=all(np.isfinite(q[k]).all() for k in F)
        b=[int((q['t']>=10-1e-9).sum()+(q['t']<=.1+1e-9).sum()),int((q['r']<=-.5+1e-9).sum()+(q['r']>=10-1e-9).sum()),int(sum((abs(q[k])>=5-1e-9).sum() for k in'uvw')),int(sum((abs(q[k])>=1000-1e-6).sum() for k in F[6:]))]; nb=max(nb,sum(b))
        rate[n]=max(float(abs(q[k]).max()) for k in('zu','zv','zw')); u=q['u']*330; i=np.unravel_index(np.argmax(u),u.shape)
        print('step %3d (%.1f s): vertical wind %.0f to %.0f m/s (top one at %.1f km, %d N, %d E), sideways up to %.0f m/s, r %.3f to %.3f, hottest %.0f C | at bounds T %d r %d wind %d rates %d | greatest wind rate %.1f (%.0f m/s2), cells above the old bound %d'%(
            n,n*.0606,u.min(),u.max(),i[0]*.5,90-i[1],i[2],max(abs(q[k]).max() for k in'vw')*330,q['r'].min(),q['r'].max(),q['t'].max()*273.15-273.15,*b,rate[n],rate[n]*acc,int(sum((abs(q[k])>1).sum() for k in F[6:]))))
    s=S[run]=[m(run,n) for n in(25,50,75,100)]; far_,rho_=min(x['far'] for x in s),min(x['rho'] for x in s)
    print('1. finite',ok(fin and all(x['fin'] for x in s))); print('2. cells at a bound %d (10)'%nb,ok(nb<=10)); print('3. far density %.3f (-0.15), lowest density %.4f (0)'%(far_,rho_),ok(far_>=-.15 and rho_>0))
    print('4. dust noise %.3f (0.28)'%s[-1]['noise'],ok(s[-1]['noise']<=.28)); print('5. greatest wind rate %.1f at step 100, %.1f at step 50'%(rate[100],rate[50]),ok(rate[100]<=rate[50]))
print('=== plume at step 100'); K='ground widest top width2 hot wind noise'.split(); print('%-10s'%''+' '.join('%9s'%k for k in K))
for nm,x in(('plumecom',m('plumecom',100)),('cap0',S['cap0'][-1]),('capb',S['capb'][-1])): print('%-10s'%nm+' '.join('%9.3f'%x[k] for k in K))
