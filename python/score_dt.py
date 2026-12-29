# Score the time step test (run_dt.sh) from the restart files.
import numpy as np,os
P='output_dt%d-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'; F='t r c u v w zt zr zc zu zv zw'.split()
def load(f,n):
    assert os.path.getsize(P%(f,n))==56+8*12*41*181*361,'restart file is not from a 41-level run'
    a=np.memmap(P%(f,n),dtype='<f8',mode='r',offset=56,shape=(12,41,181,361)); return dict(zip(F,a))
la=np.radians(90-np.arange(181))[:,None]; lo=np.radians(np.arange(361))[None]; b,l=np.radians(15),np.radians(275)
near=np.degrees(np.arccos(np.clip(np.sin(la)*np.sin(b)+np.cos(la)*np.cos(b)*np.cos(lo-l),-1,1)))<15
def capped(d):
    e=1e-12; return (int((d['t']>=10-e).sum()+(d['t']<=.1+e).sum()+(d['r']<=-.5+e).sum()),
        int(sum((np.abs(d[k])>=5-e).sum() for k in'uvw')), int(sum((np.abs(d[k])>=1-e).sum() for k in F[6:])))
def line(f,n):
    d=load(f,n); far=~near; w=[float(np.sqrt((d[k][1:40][:,far]**2).mean())*330) for k in'uvw']
    return 'hottest %7.1f C, fastest u %6.1f v %6.1f w %6.1f m/s, at bounds T/r %d, wind %d, rates %d; wind rms beyond 15 deg u %.4f v %.3f w %.3f'%(
        d['t'].max()*273.15-273.15,*(np.abs(d[k]).max()*330 for k in'uvw'),*capped(d),*w)
if __name__=='__main__':
    for n1 in(100,500):
        R=load(1,n1); print('--- %.1f s'%(n1*.0606)); print(' 1 x',line(1,n1))
        for f in(2,5,10):
            if not os.path.exists(P%(f,n1//f)): print('%2d x missing'%f); continue
            d=load(f,n1//f); o=[]
            for k in F[:6]:
                ref=(R[k]-np.median(R[k][...,:-1],-1,keepdims=True))[1:40][:,near]; o.append('%s %.3f'%(k,np.sqrt((((d[k]-R[k])[1:40][:,near])**2).mean()/(ref**2).mean())))
            print('%2d x'%f,line(f,n1//f)); print('     relative difference:',', '.join(o))
    print('--- 10 x, continued')
    for n in(50,150,300,450,500):
        if os.path.exists(P%(10,n)): print('%5.0f s'%(n*.606),line(10,n))
