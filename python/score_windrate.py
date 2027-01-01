# Stored rate of the vertical wind against the forces in the plume core (1 to 6.5 km, 4 deg around 15 N 275 E), and the
# vertical wind at the hot ground, for the runs of ASTIM-BUOYANCY with lift. m/s2, weighted with 1 + r.
import numpy as np
F='t r c u v w zt zr zc zu zv zw'.split(); rm=(1+.025*np.arange(61))[:,None,None]; d=np.radians(1); acc=330**2/20000
sc=np.maximum(.4,np.sin(np.radians(np.arange(181.))))[None,:,None]
def L(run,n):
    m=np.memmap('output_%s-66/[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%(run,n),dtype='<f8',mode='r',offset=56).reshape(12,61,181,361); return {k:np.array(m[i][:20,60:91]) for i,k in enumerate(F)}
B=np.s_[2:14,11:20,271:280]                                      # plume core, 1 to 6.5 km, 4 deg around 15 N 275 E
for run in('latebh','latebr','latebi','latebm'):
    for n in(550,600):
        q=L(run,n); t,r,u,v,w=[q[k] for k in'truvw']; R,D=rm[:20],sc[:,60:91]
        T0=np.median(t[:,:,:-1],2,keepdims=True); r0=np.median(r[:,:,:-1],2,keepdims=True)
        lift=9.8066*(t/T0-1); pf=-t/(1+r)*np.gradient(r-r0,.025,axis=0)*acc
        ad=-(u*np.gradient(u,.025,axis=0)+v*np.gradient(u,d,axis=1)/R+w*np.gradient(u,d,axis=2)/R/D)*acc+(v*v+w*w)/R*acc
        f=(lift+pf+ad)[B]; z=q['zu'][B]*acc; rho=(1+r)[B]; M=lambda x:(x*rho).sum()/rho.sum()
        H=(t-T0)[0,:,240:312]; print('%s %d core mean m/s2: lift %.1f pressure %.1f carried %.1f sum %.1f | stored %.1f | rms of stored - sum %.1f | core wind %.0f m/s, ground hottest %.0f C'%(run,n,M(lift[B]),M(pf[B]),M(ad[B]),M(f),M(z),(z-f).std(),M(u[B])*330,t[0].max()*273.15-273.15))
    b=np.s_[:3,6:25,266:285]; h=q['t'][b][0]>300/273.15+1
    print('   hot ground (> 300 C): mean vertical wind at level 0/1/2',np.round(q['u'][b][:,h].mean(1)*330,1),'m/s')
