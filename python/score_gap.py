# Mismatch between the stored density rate zr and the rate implied by the wind
# (the solver's own r equation, longitude terms dropped), rms over levels 2-37 and
# latitudes 87N-87S of the longitude-277 slice. usage: score_gap.py <output dir> ...
import numpy as np,re,sys
dr,dt=.025,np.radians(1.);rm=(1+dr*np.arange(41))[:,None];th=np.radians(np.arange(181.))[None]
sc=np.maximum(.4,np.sin(th));ct=np.cos(th);R=lambda x:np.sqrt((x[2:38,3:178]**2).mean())
Dr=lambda a:np.gradient(a,dr,axis=0);Dt=lambda a:np.gradient(a,dt,axis=1)
def S(run,n):
    s=open(f'{run}/[66Ma_Golonka.xyz]_Yuc_zonal_277_{n}.vtk').read()
    g=lambda k:(lambda m:np.array(s[m.end():].split(None,7421)[:7421],float).reshape(41,181))(re.search(r'SCALARS '+k+r' .*\nLOOKUP_TABLE.*\n',s))
    return g('u')/330,g('v')/330,g('r_imp')/1.2041,g('zr')
for run in sys.argv[1:]:
    print(run)
    for n in(20,100,200,300,400,500):
        u,v,r,z=S(run,n);q=-(u*Dr(r)+v/rm*Dt(r))-(1+r)*(Dr(u)+2*u/rm+Dt(v)/rm+v*ct/(sc*rm))
        print('  step %d stored %.3f implied %.3f gap %.3f | r min %.3f max %.3f, u rms %.2f v rms %.2f m/s'%(n,R(z),R(q),R(z-q),r.min(),r.max(),R(u)*330,R(v)*330))
