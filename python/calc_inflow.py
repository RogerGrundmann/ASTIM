# Separate calculation in height and distance from the impact (round, flat ground, no rotation, no wind):
# air with gravity and buoyancy, dust carried along, closed ground, calm normal air above the open top.
#   python3 calc_inflow.py NAME CELLS_PER_MODEL_CELL DZ [wide] [top=KM]     writes output_inflow/NAME.npz
# "wide" gives the pulse no sideways edge; it must then equal the single-column calculation of score_buoy.py.
import numpy as np,sys,os
import score_buoy as B,score_imp as I
from score_weak import J,K
L=20000.; kap=B.kap; W=np.sqrt(111.2e3*111.2e3*np.cos(np.radians(15)))      # mean cell width at 15 deg N
A=6.871; ROUT=12; TM=(30.3,121.2,242.4,363.6,484.8,606.)
def mc(a): x,y=a[...,1:],a[...,:-1]; return np.where(x*y>0,np.sign(x)*np.minimum(np.minimum(2*abs(x),2*abs(y)),abs(x+y)/2),0)
def hllc(l,r):
    """l, r: density, wind across the face, wind along it, pressure, dust per air mass."""
    e=[q[3]/(kap-1)+.5*q[0]*(q[1]**2+q[2]**2) for q in(l,r)]; c=[np.sqrt(kap*q[3]/q[0]) for q in(l,r)]
    sl=np.minimum(l[1]-c[0],r[1]-c[1]); sr=np.maximum(l[1]+c[0],r[1]+c[1]); ml,mr=l[0]*(sl-l[1]),r[0]*(sr-r[1])
    sm=(r[3]-l[3]+ml*l[1]-mr*r[1])/(ml-mr); out=[]
    for q,E,s,m in((l,e[0],sl,ml),(r,e[1],sr,mr)):
        U=np.stack([q[0],q[0]*q[1],q[0]*q[2],E]); F=q[1]*U; F[1]+=q[3]; F[3]+=q[3]*q[1]
        d=m/(s-sm); Us=np.stack([d,d*sm,d*q[2],d*(E/q[0]+(sm-q[1])*(sm+q[3]/m))]); out.append((F,F+s*(Us-U)))
    f=np.where(sl>=0,out[0][0],np.where(sm>=0,out[0][1],np.where(sr>0,out[1][1],out[1][0])))
    return np.concatenate([f,(f[0]*np.where(f[0]>=0,l[4],r[4]))[None]])
def run(name,nc,dz,wide=False):
    T0=I.load('stc',50)['t'][:,J,K]; z=np.arange(dz/2,L,dz); zf=np.arange(0,L+1,dz); rb,pb,_=B.background(T0,z); rf,pf,_=B.background(T0,zf); rb,pb,rf,pf=[a[:,None] for a in(rb,pb,rf,pf)]
    n=4 if wide else ROUT*nc+1; x=np.arange(n)/nc; xf=np.maximum(np.arange(n+1)-.5,0)*W/nc; vol=(xf[1:]**2-xf[:-1]**2)/2; ge=-np.diff(pf,axis=0)/dz/rb
    d2=0*x if wide else x**2; amp=A*np.exp(-np.log(2)/9*(((z[:,None]-2000)/500)**2+d2[None])/.5); c0=np.where((x<5)[None]&(z<3000)[:,None],np.cos(np.pi/2*np.minimum(x/5,1))[None]**2*np.cos(np.pi/2*np.minimum(z/3000,1))[:,None]**2,0)
    rho=rb*np.ones(n); p=pb*(1+amp); U=np.stack([rho,0*rho,0*rho,p/(kap-1),c0]); t=0; out={}; tz=np.ones((1,n)); calm=np.stack([tz,0*tz,0*tz,tz,0*tz])
    prim=lambda U:np.stack([U[0],U[1]/U[0],U[2]/U[0],(kap-1)*(U[3]-.5*(U[1]**2+U[2]**2)/U[0]),U[4]/U[0]])
    def rhs(U):
        V=prim(U); q=V.copy(); q[0]/=rb; q[3]/=pb
        g=q[:,1::-1].copy(); g[1]*=-1; G=np.concatenate([g,q,calm,calm],1); s=mc(np.diff(G,axis=1).swapaxes(1,2)).swapaxes(1,2); m=G[:,1:-1]; l,r=(m+s/2)[:,:-1].copy(),(m-s/2)[:,1:].copy()
        for y in(l,r): y[0]*=rf; y[3]*=pf
        f=hllc(l,r); d=-np.diff(f,axis=1)/dz; d[1]-=V[0]*ge; d[3]-=V[0]*V[1]*ge
        g=q[:,:,2:0:-1].copy(); g[2]*=-1; e=q[:,:,-1:]; G=np.concatenate([g,q,e,e],2); s=mc(np.diff(G,axis=2)); m=G[:,:,1:-1]; l,r=(m+s/2)[:,:,:-1].copy(),(m-s/2)[:,:,1:].copy()
        for y in(l,r): y[0]*=rb; y[3]*=pb
        o=[0,2,1,3,4]; f=hllc(l[o],r[o])[o]; h=-np.diff(f*xf,axis=2)/vol; h[2]+=V[3]*np.diff(xf)/vol; h[2,:,0]=0; return d+h
    for x_ in TM[:1] if wide else TM:
        while t<x_-1e-9:
            V=prim(U); c=np.sqrt(kap*V[3]/V[0]); h=min(.4/((abs(V[1])+c)/dz+(abs(V[2])+c)*nc/W).max(),x_-t); a=U+h*rhs(U); U=.5*(U+a+h*rhs(a)); t+=h
        out['t%d'%round(x_)]=U.copy()
    os.makedirs('output_inflow',exist_ok=True); np.savez('output_inflow/%s.npz'%name,x=x,z=z,T0=T0,rb=rb[:,0],pb=pb[:,0],vol=vol,c0=c0,dz=dz,nc=nc,**out)
if __name__=='__main__':
    for a in sys.argv[4:]:
        if a.startswith('top='): L=B.L=1000.*float(a[4:])          # above 20 km the temperature stays as at 20 km
    run(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),'wide' in sys.argv[4:])
