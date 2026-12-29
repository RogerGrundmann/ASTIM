# Score run_lid.sh from the restart files: density drift near the poles, vertical wind, bounds.
import numpy as np,os,sys
import score_dt as S
P='output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'; lat=90-np.arange(181); pol=(abs(lat)>60)&(abs(lat)<89); H=[1,2,5,10,20,30,38,39]
for run in sys.argv[1:] or('lid0','lid1'):
    ref=None
    for n in range(300,1501,300):
        p=P%(run,n)
        if not os.path.exists(p): continue
        assert os.path.getsize(p)==56+8*12*41*181*361,'restart file is not from a 41-level run'
        d=dict(zip(S.F,np.memmap(p,dtype='<f8',mode='r',offset=56,shape=(12,41,181,361))))
        z=np.asarray(d['r']).mean(2)[:,pol].mean(1)
        if ref is None: ref=z
        w=[np.sqrt((np.asarray(d[k][1:40])**2).mean())*330 for k in'uvw']
        print('%s %4.0f s r min %.4f max %.4f | bounds T/r %d wind %d rates %d | rms u %.4f v %.3f w %.3f m/s | largest polar drift %.4f'%(run,n*.1212,d['r'].min(),d['r'].max(),*S.capped(d),*w,abs(z-ref)[1:].max()))
        print('       polar r at 0.5 1 2.5 5 10 15 19 19.5 km:',np.round(z[H],4))
