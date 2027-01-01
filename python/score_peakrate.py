# Where the greatest stored wind rates are and whether they grow (ASTIM-BUOYANCY, limit 5).
# usage: score_peakrate.py [SUFFIX of the runs, default g]
import os,sys,numpy as np
X=sys.argv[1] if len(sys.argv)>1 else 'g'; acc=330**2/20000
for n in(525,550,575,600,700,800,900,1000):
    f='output_lateb%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(X,n)
    if not os.path.exists(f): break
    m=np.memmap(f,dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); b=np.s_[:,55:96,255:296]; o=[]
    for k,i in(('up',9),('south',10),('east',11)):
        z=np.array(m[i][b])*acc; a=abs(z); p=np.unravel_index(a.argmax(),a.shape); c=z[p[0],p[1],p[2]-1:p[2]+2]
        o.append('%s %.0f at %.1f km %d N %d E (west/here/east %s), cells > 30: %d, rms %.2f'%(k,a.max(),p[0]*.5,35-p[1],p[2]+255,np.round(c),(a>30).sum(),z.std()))
    print(n,' | '.join(o))
