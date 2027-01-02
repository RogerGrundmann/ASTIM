# Score run_late.sh. Limits: see there. SUFFIX k (run_latek.sh, cooling of rising air): control late0f, the heat taken by the cooling is added back, 6b has no limit.
# usage: score_late.py [LAST STEP (600) [SUFFIX of the runs [CAP (20) [HEAT [bg]]]]]; HEAT: also limit 6, greatest total heat of lateb over that at step 500, with bg less the part from air carried through the colder background; exit code 1 if a limit from 1 on is missed
import sys,numpy as np
V=sys.argv[1:]; LAST=int(V[0]) if V else 600; X=V[1] if len(V)>1 else ''; CAP=float(V[2]) if len(V)>2 else 20.; HEAT=float(V[3]) if len(V)>3 else 0.; BG=len(V)>4; COOL=X=='k'; name=lambda run:run+('f' if COOL and run=='late0' else X); sys.argv=sys.argv[:1]; bad=0
exec(open('score_plumefrz.py').read().split('\nA={')[0])               # m(run,step)
F='t r c u v w zt zr zc zu zv zw'.split(); acc=330**2/20000
def load(run,n): return dict(zip(F,np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361)))
rm=(1+.025*np.arange(61))[:,None,None]; sc=np.maximum(.4,np.sin(np.radians(np.arange(181.))))[None,:,None]; d=np.radians(1); near=np.s_[1:59,55:96,255:296]
def forces(q):
    t,r=np.array(q['t']),np.array(q['r']); a=t/(1+r); T0=np.median(t[:,:,:-1],2,keepdims=True)
    return max(float(abs(a*np.gradient(r,h,axis=x)/k)[near].max()) for h,x,k in((.025,0,1),(d,1,rm),(d,2,rm*sc)))*acc,float(9.8066*(t/T0-1)[near].max())
def heat(q,g=1.):                                                            # temperature above the zonal median x volume x (1 + r), within 30 deg of the impact
    t=np.array(q['t']); N=np.s_[:,45:106,245:306]; return float(((t-np.median(t[:,:,:-1],2,keepdims=True))[N]*(1+np.array(q['r'])[N])*(rm**2*np.sin(np.radians(np.arange(181.)))[None,:,None]*np.r_[g,np.ones(60)][:,None,None])[:,45:106]).sum())
def back(q):                                                            # change of heat() per step by carrying air through the background temperature (zonal median)
    J=np.s_[44:107]; T=np.median(np.array(q['t'][:,J,:-1]),2); N=np.s_[1:-1,45:106,245:306]; W=(rm**2*np.sin(np.radians(np.arange(181.)))[None,:,None])[1:-1,45:106]
    return -float(((1+np.array(q['r'][N]))*W*(q['u'][N]*np.gradient(T,.025,axis=0)[1:-1,1:-1,None]+q['v'][N]*(np.gradient(T,d,axis=1)[:,:,None]/rm)[1:-1,1:-1])).sum())*.0606*330/20000
def cool(q):                                                            # change of heat() per step by the cooling of rising air, - g/cp * T/T_start * u
    t=np.array(q['t'][:,45:106]); T=np.median(t[:,:,:-1],2,keepdims=True); K=np.s_[1:-1,:,245:306]; W=(rm**2*np.sin(np.radians(np.arange(181.)))[None,:,None])[1:-1,45:106]
    return -float(((1+np.array(q['r'][1:-1,45:106,245:306]))*W*(t/T)[K]*q['u'][1:-1,45:106,245:306]).sum())*9.8066/(3.5*287.1)*20000/273.15*.001
def ok(b):
    global bad; bad+=not b; return 'ok' if b else 'MISSED'
wr=lambda q:max(float(abs(q[k]).max()) for k in('zu','zv','zw'))
q=load('latep',500); p,l=forces(q); print('0. step 500: pressure force %.1f m/s2 (5.4), stored wind rate %.2f (1), lift %.1f m/s2 (%.0f)'%(p,wr(q),l,CAP*acc),ok(p<acc and wr(q)<1 and l<CAP*acc)); bad=0; H0=heat(q); H={}; B0=back(q)/H0; C0=cool(q)/H0; G0=heat(q,.5); D={}
R={}; S={}; C={}
for run in('late0','lateb'):
    fin=True; nb=0; bs,bp,np_=0.,B0,500; cs,cp=0.,C0; use=COOL and run=='lateb'; print('=== '+run)
    for n in([525,550,575,600] if LAST<=600 else [525,550,575,*range(600,LAST+1,50)] if use else [525,*range(600,LAST+1,100)]):
        q=load(name(run),n); fin&=all(np.isfinite(q[k]).all() for k in F); b=[int((q['t']>=10-1e-9).sum()+(q['t']<=.1+1e-9).sum()),int((q['r']<=-.5+1e-9).sum()+(q['r']>=10-1e-9).sum()),int(sum((abs(q[k])>=5-1e-9).sum() for k in'uvw')),int(sum((abs(q[k])>=CAP-1e-9).sum() for k in F[6:]))]
        nb=max(nb,sum(b)); R[run,n]=wr(q); H[run,n]=heat(q)/H0; x=back(q)/H0; bs+=(x+bp)/2*(n-np_); y=cool(q)/H0 if use else 0.; cs+=(y+cp)/2*(n-np_) if use else 0.; bp,cp,np_=x,y,n; C[run,n]=H[run,n]-bs-cs; D[run,n]=heat(q,.5)/G0-(bs+cs)*H0/G0; p,l=forces(q); u=q['u']*330; i=np.unravel_index(np.argmax(u),u.shape)
        print('step %4d (%.1f s): vertical wind %.0f to %.0f m/s (top one at %.1f km, %d N, %d E), sideways up to %.0f, r %.3f..%.3f, hottest %.0f C, pressure force %.1f, lift %.1f, stored wind rate %.1f m/s2, heat %.3f of step 500 (%.3f without the background part), at bounds T r wind rates %s'%(n,n*.0606,u.min(),u.max(),i[0]*.5,90-i[1],i[2],max(abs(q[k]).max() for k in'vw')*330,q['r'].min(),q['r'].max(),q['t'].max()*273.15-273.15,p,l,R[run,n]*acc,H[run,n],C[run,n],b)+(', cooling took %.3f (added back)'%-cs if use else ''))
    s=S[run]=m(name(run),LAST); print('1. finite',ok(fin and s['fin'])); print('2. cells at a bound %d (10)'%nb,ok(nb<=10)); print('3. far density %.3f (-0.15), lowest density %.4f (0)'%(s['far'],s['rho']),ok(s['far']>=-.15 and s['rho']>0))
x=S['lateb']['noise']/S['late0']['noise']; print('4. dust noise lateb / late0 %.2f (1.25)'%x,ok(x<=1.25)); print('5. stored wind rate of lateb %.1f m/s2 at step %d, %.1f at step 525'%(R['lateb',LAST]*acc,LAST,R['lateb',525]*acc),ok(R['lateb',LAST]<=R['lateb',525]))
if HEAT: x=max(v for(r,n),v in(C if BG else H).items() if r=='lateb'); print('6. total heat of lateb'+' without the background part'*BG+' at most %.3f of step 500 (%.2f)'%(x,HEAT),ok(x<=HEAT))
if BG: x=max(v for(r,n),v in D.items() if r=='lateb'); print('6b. the same with the ground level as half a layer at most %.3f (%.2f)'%(x,HEAT),'reported, no limit' if COOL else ok(x<=HEAT))
K='ground widest top width2 hot wind noise'.split(); print('%-8s'%('step %d'%LAST)+' '.join('%9s'%k for k in K))
for n in('late0','lateb'): print('%-8s'%n+' '.join('%9.3f'%S[n][k] for k in K))
if LAST>600:
    for n in range(600,LAST+1,100):
        for r in('late0','lateb'): x=m(name(r),n); print('%4d %-6s'%(n,r)+' '.join('%9.3f'%x[k] for k in K))
sys.exit(1 if bad else 0)
