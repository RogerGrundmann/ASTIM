# Does the plume settle, and does it reach the model top at 30 km? Runs of ASTIM-BUOYANCY from the restart files, within
# 20 deg of the impact. usage: score_top.py [SUFFIX of the runs, default f]
import os,sys,numpy as np
X=sys.argv[1] if len(sys.argv)>1 else 'f'; b=np.s_[:,55:96,255:296]
TOP={}
for run in(('latebf','latebk') if X=='k' else ('late0'+X,'lateb'+X)):
    print(run); D={}
    for n in(600,*range(700,2001,100)):
        f='output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n)
        if not os.path.exists(f): break
        m=np.memmap(f,dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); t=np.array(m[0]); T=np.median(t[:,:,:-1],2,keepdims=True); a=((t-T)*273.15)[b]; r=np.array(m[1][b]); c=np.array(m[2][b]); u=np.array(m[3][b])*330; p=u.max((1,2)); g=lambda x,y:x.max((1,2))>y
        h=lambda q:np.nonzero(q)[0].max()*.5 if q.any() else 0; C=c.max(); D[n]=(p.max(),h(c.max((1,2))>.01*C),h(g(a,100)),abs(u[59]).max())
        TOP[run,n]=D[n][1]
        print('%4d (%5.1f s): fastest rising %4.0f m/s at %4.1f km | reach of air > 100 C too hot %4.1f km, dust (1 %% of greatest) %4.1f km, rise > 10 m/s %4.1f km, > 1.5 m/s %4.1f km | at 25 / 29.5 km: wind %.1f / %.1f m/s, density change %.3f / %.3f'%(n,n*.0606,p.max(),p.argmax()*.5,h(g(a,100)),h(c.max((1,2))>.01*C),h(p>10),h(p>1.5),abs(u[50]).max(),abs(u[59]).max(),abs(r[50]-np.median(r[50])).max(),abs(r[59]-np.median(r[59])).max()))
if 2000 in D:                                                          # limits of run_latefm.sh, for the run with lift
    ok=lambda b:'ok' if b else 'MISSED'; M=max(v[0] for v in D.values()); e=D[2000]; w=max(v[3]/v[0] for v in D.values())
    print('7. hot air and dust up to %.1f km (25), wind at 29.5 km at most %.1f %% of the fastest rising air (10)'%(max(e[1:3]),100*w),ok(max(e[1:3])<=25 and w<=.1))
    print('settled? fastest rising air %.0f %% of its greatest (80 or less), dust top %+.1f km from step 1800 to 2000 (1 or less):'%(100*e[0]/M,e[1]-D[1800][1]),'yes' if e[0]<=.8*M and e[1]-D[1800][1]<=1 else 'no')
    if X=='k':                                                         # limit of run_latek.sh
        a,b=(TOP[q,2000]-TOP[q,1600] for q in('latebk','latebf')); print('8. dust top from step 1600 to 2000 (97 to 121 s) %+.1f km, without cooling %+.1f km (at most half)'%(a,b),ok(a<=.5*b))
