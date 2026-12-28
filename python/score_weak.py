# Score run_weak.sh from the restart files against a separate one-dimensional calculation.
import numpy as np
import score_imp as I,score_dt as S
np.set_printoptions(linewidth=170,suppress=True)
J,K=75,275; a0=330.; L=20000.; kap=1.4; C=2*7.29e-5*L/a0; rms=lambda a:float(np.sqrt((np.asarray(a)**2).mean()))
def ref(times,T0,rb,new=True,dz=50.,cool=False):
    # linear sound equations in one column, staggered grid, closed ground; T0, rb on the 500 m grid
    z=np.arange(0,L+1,500.); zc=np.arange(dz/2,L,dz); ze=np.arange(0,L+1,dz); f=lambda x,y:np.interp(x,z,y)
    T,B=f(zc,T0),1+f(zc,rb); Te,Be=f(ze,T0),1+f(ze,rb); dT=np.gradient(T0,500.); dTc=f(zc,dT)
    t=.02*T*np.exp(-np.log(2)/9*((zc-2000)/500)**2/.5); r=0*t; u=0*ze; out={}
    def F(): 
        g=np.zeros_like(ze); g[1:-1]=-a0**2*((Te/Be)[1:-1]*np.diff(r)/dz+np.diff(t)/dz)/kap if new else -a0**2*(Te/Be)[1:-1]*np.diff(r)/dz; return g
    u=F()*11*.001*L/a0; h=.05; n=0; u=u+F()*h/2          # start wind: 11 steps of 0.001
    for n in range(1,int(round(max(times)/h))+2):
        r=r-h*B*np.diff(u)/dz; t=t-h*(u[1:]+u[:-1])/2*dTc-(h*(kap-1)*T*np.diff(u)/dz if cool else 0)
        for x in times:
            if abs(n*h-x)<=h/2 and x not in out: out[x]=(np.interp(z,ze,u+F()*h/2),np.interp(z,zc,r),np.interp(z,zc,t))
        u=u+F()*h
    return out
rm=I.rm; th=I.th; sc=I.sc; d=I.d; D=lambda a,x,h:np.gradient(a,h,axis=x)
def rates(q,bal,new):
    r,t,u,v,w=(q[k] for k in'rtuvw'); G=lambda a:(D(a,0,.025),D(a,1,d)/rm,D(a,2,d)/(rm*sc)); rb,tb=bal
    p=[(t/(1+r)*x+y)/kap for x,y in zip(G(r-rb),G(t-tb))] if new else [t/(1+r)*x for x in G(r-rb)]
    # t/(1+r)*grad(rb) stays as in the original
    p=[x+t/(1+r)*y for x,y in zip(p,G(rb+0*r))]; A=lambda a:sum(x*y for x,y in zip((u,v,w),G(a))); ct=np.cos(th)/sc
    return(-A(u)+(v*v+w*w)/rm-p[0]+C*np.sin(th)*w, -A(v)-(u*v-w*w*ct)/rm-p[1]+C*np.cos(th)*w, -A(w)-(w*u+v*w*ct)/rm-p[2]-C*(np.cos(th)*v+np.sin(th)*u))
box=np.s_[2:39,66:85,266:285]
def near_bounds(q): return int((q['t']>9.9).sum()+(q['t']<.11).sum()+(q['r']<-.49).sum()+(q['r']>9.9).sum()+sum((np.abs(q[k])>4.99).sum() for k in'uvw')+sum((np.abs(q[k])>999.99).sum() for k in S.F[6:]))
if __name__=='__main__':
    X={}
    def get(run,n): return X.setdefault((run,n),I.load(run,n))
    c1=get('wc1',100); T0=c1['t'][:,J,K]; rb=c1['r'][:,J,K]; R=ref((3.03,6.06,12.12,24.24),T0,rb); Ro=ref((6.06,12.12),T0,rb,False)
    dif=lambda a,na,b,nb,k:get(a,na)[k]-get(b,nb)[k]
    ok=lambda v,l:'%.3f (limit %.2f) %s'%(v,l,'met' if v<=l else 'MISSED')
    print('1. cells near bounds:',{r:near_bounds(get(r,n)) for r,n in(('wa1',200),('wa1h',200),('wa0',100),('wb1',100),('wb0',100))})
    for n in(25,50,100):
        u=dif('wa1',n,'wc1',n,'u')[:,J,K]*a0; f=R[n*.1212 if 0 else round(n*.1212,2)][0]
        print('   %.1f s u m/s model'%(n*.1212),np.round(u[:20],2)); print('         calculated ',np.round(f[:20],2),' rms diff %.3f'%(rms((u-f)[1:40])/rms(f[1:40])))
    print('2.',ok(rms((u-f)[1:40])/rms(f[1:40]),.15))
    g=get('wa1',200); rr=(g['r']-c1['r'])[2:7,J,K]; tt=(g['t']-c1['t'])[2:7,J,K]; q=R[24.24]
    print('   24.2 s, 1..3 km: density change model',np.round(rr,4),'calculated',np.round(q[1][2:7],4),'pressure balance would be',np.round(-tt/T0[2:7]*(1+rb[2:7]),4)); print('3.',ok(abs(rr.mean()/q[1][2:7].mean()-1),.10))
    m=lambda a,n,b:np.abs(dif(a,n,b,n,'u')[box]).max()*a0
    print('4. fastest u wa0 %.3f, wa1 %.3f:'%(m('wa0',100,'wc0'),m('wa1',100,'wc1')),ok(m('wa0',100,'wc0')/m('wa1',100,'wc1'),.10))
    print('5. fastest u wb1 %.3f, wb0 %.3f:'%(m('wb1',50,'wc1'),m('wb0',50,'wc0')),ok(m('wb1',50,'wc1')/m('wb0',50,'wc0'),.10))
    h=(get('wa1h',200)['u']-c1['u'])[box]; f1=dif('wa1',100,'wc1',100,'u')[box]; print('6.',ok(rms(h-f1)/rms(f1),.10))
    a,b=get('wa1',25),get('wc1',25); med=lambda x:np.median(x[...,:-1],-1,keepdims=True); bal=(med(b['r']),med(b['t']))
    for nm,x,y in zip(('zu','zv','zw'),rates(a,bal,True),rates(b,bal,True)):
        s=(a[nm]-b[nm])[box]; e=(x-y)[box]; print('7. %s'%nm,ok(rms(s-e)/rms(e),.10),' slope %.3f'%((s*e).sum()/(e*e).sum()))
