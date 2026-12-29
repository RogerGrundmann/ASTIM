# ASTIM-RGAP: which part of the solver pulls the stored density rate zr away from the rate q implied by the wind?
# Reads one restart file (step 500) and gives, per 10 steps, the change of the gap g = zr - q by
#   S  stored wind rates zu,zv,zw differing from the forces        (1+r) * div(z - a)
#   D  the code's analytic divergence of the forces against its    (1+r) * (div(a) - div_code)
#      numerical one; nearly all of it is grid-scale noise of the pressure term
#   A  advection of the stored against the implied density rate    V * (grad zr - grad q)
#   F  one smoothing pass over all fields                          g(smoothed) - g
# usage: budget_rgap.py RUN ...   (rgapcor: no impact, with Coriolis part; fixsign: basic run)
import sys,numpy as np
from numpy import gradient as G
N='t r c u v w zt zr zc zu zv zw'.split(); dr,h=.025,np.radians(1.); C0=2*7.29e-5*6371000/330
R=(1+dr*np.arange(41))[:,None,None]; th=np.radians(np.arange(181.))[None,:,None]; s0=np.sin(th); s=np.maximum(.4,s0); c=np.cos(th); cot=c/s
Dr=lambda a:G(a,dr,axis=0); Dt=lambda a:G(a,h,axis=1)
def Dp(a): x=(np.roll(a,-1,2)-np.roll(a,1,2))/(2*h); x[...,0]=x[...,-1]=(a[...,1]-a[...,-2])/(2*h); return x
def d2(a,ax,d):
    x=np.zeros_like(a); i=[slice(None)]*3; m,p,o=i[:],i[:],i[:]; m[ax]=slice(0,-2); p[ax]=slice(2,None); o[ax]=slice(1,-1); x[tuple(o)]=(a[tuple(p)]-2*a[tuple(o)]+a[tuple(m)])/d**2; return x
div=lambda u,v,w:Dr(u)+(2*u+v*cot+Dt(v))/R+Dp(w)/(R*s)
imp=lambda r,u,v,w:-(1+r)*div(u,v,w)-u*Dr(r)-v/R*Dt(r)-w/(R*s)*Dp(r)
def force(q):
    t,r,u,v,w=(q[k] for k in 'truvw'); ad=lambda x:u*Dr(x)+v/R*Dt(x)+w/(R*s)*Dp(x); f=t/(1+r)
    return -ad(u)+(v*v+w*w)/R-f*Dr(r), -ad(v)-u*v/R+w*w*cot/R-f*Dt(r)/R+C0*c*w, -ad(w)-u*w/R-v*w*cot/R-f*Dp(r)/(R*s)-C0*c*v
def code(q,cor):      # d2udrdt + d2vdthedt/rm + d2wdphidt/rmsinthe + (2 a_u + cot a_v)/rm as in RK_RHS, use_correct_pressure_sign
    t,r,u,v,w=(q[k] for k in 'truvw'); rc=1+r; mix=lambda x,A,B:A(B(x)); ur,ut,up=Dr(u),Dt(u),Dp(u); vr,vt,vp=Dr(v),Dt(v),Dp(v); wr,wt,wp=Dr(w),Dt(w),Dp(w); rr,rt,rp=Dr(r),Dt(r),Dp(r); rs=R*s
    A=-u*d2(u,0,dr)-v*mix(u,Dr,Dt)/R-w*mix(u,Dr,Dp)/rs-ur*ur+(v/R**2-vr/R)*ut+(w/(R*R*s)-wr/rs)*up+2/R*(v*vr+w*wr)-(v*v+w*w)/R**2+t/rc*(-d2(r,0,dr)+rr*rr/rc)
    B=-u*mix(v,Dr,Dt)-v*d2(v,1,h)/R-w*mix(v,Dt,Dp)/rs-ut*vr-(u+vt)*vt/R-(-w*cot+wt)*vp/rs-v/R*ut-w*w/(R*s*s)+2*cot/R*w*wt+t/(rc*R)*(-d2(r,1,h)+rt*rt/rc)
    E=-u*mix(w,Dr,Dp)-v*mix(w,Dt,Dp)/R-w*d2(w,2,h)/rs-up*wr-vp*wt/R-(u+wp/s+v*cot)*wp/R-w/R*(up+cot*vp)+t/(rc*rs)*(-d2(r,2,h)+rp*rp/rc)
    if cor: B=B+C0*(c*wt-s0*w); E=E-C0*c*vp
    return A,B,E
def smooth(a):
    for ax,per in((2,1),(1,0),(0,0)):
        i=np.arange(a.shape[ax]); n=len(i); m,p=((i-1)%n,(i+1)%n) if per else (np.maximum(i-1,0),np.minimum(i+1,n-1)); a=a+.125*(a.take(m,ax)-2*a+a.take(p,ax))
    return a
band=lambda lo,hi:(abs(90-np.arange(181))>=lo)&(abs(90-np.arange(181))<hi)
def main(run):
    a=np.memmap(f'output_{run}-66/[66Ma_Golonka.xyz]_ImpactSound_500.bin',dtype='<f8',mode='r',offset=56).reshape(12,41,181,361); q={k:np.array(x) for k,x in zip(N,a)}
    t,r,u,v,w=(q[k] for k in 'truvw'); z=[q[k] for k in('zu','zv','zw')]; cor='rgapcor' in run; Q=imp(r,u,v,w); g=q['zr']-Q; f=force(q); A,B,E=code(q,cor)
    dc=A+B/R+E/(R*s)+(2*f[0]+cot*f[1])/R; T=.01
    P=dict(S=(1+r)*div(*[x-y for x,y in zip(z,f)])*T, D=(1+r)*(div(*f)-dc)*T, A=(-u*Dr(g)-v/R*Dt(g)-w/(R*s)*Dp(g))*T)
    S={k:smooth(x) for k,x in q.items()}; P['F']=S['zr']-imp(S['r'],S['u'],S['v'],S['w'])-g; P['sum']=sum(P.values())
    print(run,'step 500; levels 2-37'); I=slice(3,37)
    for nm,(lo,hi) in dict(all=(3,90),tropics=(3,30),mid=(30,50),sub=(50,66),clamp=(66,87)).items():
        b=band(lo,hi) if nm!='all' else band(0,87); m=np.s_[I]; X=g[m][:,b][...,1:-1]; o=np.sqrt((X**2).mean())
        print('  |lat| %-8s gap %.3f (share %.2f) zonal mean part %.2f |'%(nm,o,(X**2).sum()/(g[m][:,band(0,87)][...,1:-1]**2).sum(),np.sqrt((X.mean(2)**2).mean())/o),' '.join('%s %.4f (%+.2f)'%(k,np.sqrt((Y**2).mean()),(X*Y).mean()/(o*o)) for k,Y in((k,p[m][:,b][...,1:-1]) for k,p in P.items())),'   [rms per 10 steps (growth of the gap per 10 steps)]')
if __name__=='__main__':
    for x in sys.argv[1:]: main(x)
