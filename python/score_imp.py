# Score run_imp.sh from the restart files (steps of 0.121 s).
import numpy as np,os
import score_dt as S
P='output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'; near=S.near
def load(run,n,cut=41):   # the lowest 41 levels (0 to 20 km), or all with cut=None
    a=np.memmap(P%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,-1,181,361); return {k:np.array(x[:cut]) for k,x in zip(S.F,a)}
rm=(6371000./20000+.025*np.arange(41))[:,None,None]; th=np.radians(np.arange(181.))[None,:,None]; sc=np.maximum(.4,np.sin(th)); d=np.radians(1.)
def implied(q):
    r,u,v,w=(q[k] for k in'ruvw'); D=lambda a,x,h:np.gradient(a,h,axis=x)
    div=D(u,0,.025)+(2*u+v*np.cos(th)/sc)/rm+D(v,1,d)/rm+D(w,2,d)/(rm*sc)
    return -(1+r)*div-u*D(r,0,.025)-v/rm*D(r,1,d)-w/(rm*sc)*D(r,2,d)
A=(np.sin(th)*np.ones((1,181,361)))[0]*near
def mass(r): return float((r[1:40].mean(0)*A).sum()/A.sum())
if __name__=='__main__':
    for n in(50,100,150,200,250):
        R=load('imp0',n); print('--- %.1f s'%(n*.1212))
        for run in('dt2','imp0','imp1'):
            q=load(run,n) if run!='imp0' else R; c=q['c'].max(0)*1680*1000; g=(q['zr']-implied(q))[2:39][:,near]; i=implied(q)[2:39][:,near]
            print('%-5s hottest %6.1f C, r %.3f..%.3f, fastest u %6.1f m/s, bounds T/r %d wind %d rates %d | rate stored %.4f implied %.4f mismatch %.4f | mean r near %.5f, near flux rate %.5f'%(run,q['t'].max()*273.15-273.15,q['r'].min(),q['r'].max(),abs(q['u']).max()*330,*S.capped(q),np.sqrt((q['zr'][2:39][:,near]**2).mean()),np.sqrt((i**2).mean()),np.sqrt((g**2).mean()),mass(q['r']),float((implied(q)[1:40].mean(0)*A).sum()/A.sum())))
            if run!='imp0':
                o=[]
                for k in S.F[:6]:
                    ref=(R[k]-np.median(R[k][...,:-1],-1,keepdims=True))[1:40][:,near]; o.append('%s %.3f'%(k,np.sqrt((((q[k]-R[k])[1:40][:,near])**2).mean()/(ref**2).mean())))
                print('      relative difference to imp0:',', '.join(o))
