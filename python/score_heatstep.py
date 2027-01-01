# Heat step by step (ASTIM-BUOYANCY): change stepped by the program against the stored rates, % of the heat at step 900 per
# second, ground level as half a layer. First: mkdir output_latebgs-66, link [66Ma_Golonka.xyz]_ImpactSound_900.bin of
# output_latebg-66 into it, then ../cli/yucatan x config_latebgs.xml (12 steps, every step saved, 4.6 GB).
import numpy as np
S='output_latebgs-66/'; d=np.radians(1); rm=(1+.025*np.arange(61))[:,None,None]; J,K=np.s_[45:106],np.s_[245:306]
W=rm**2*np.sin(np.radians(np.arange(45,106.)))[None,:,None]*np.r_[.5,np.ones(60)][:,None,None]; sec=.0606; old=None; H=None
for n in range(900,913):
    m=np.memmap(S+'[66Ma_Golonka.xyz]_ImpactSound_%d.bin'%n,dtype='<f8',mode='r',offset=56).reshape(12,61,181,361)
    t=np.array(m[0][:,J]); T=np.median(t[:,:,:-1],2,keepdims=True); t=t[:,:,K]; r,zt,zr,u,v=[np.array(m[i][:,J,K]) for i in(1,6,7,3,4)]; a=t-T; R=1+r
    if H is None: H=(a*R*W).sum()
    f=100/H*330/20000; q=lambda x:(x*W).sum()*f
    bg=-q(R*(u*np.gradient(T[:,:,0],.025,axis=0)[:,:,None]+v*np.gradient(T[:,:,0],d,axis=1)[:,:,None]/rm))
    now=(q(R*zt),q(a*zr)); i=np.unravel_index(t.argmax(),t.shape); s=''
    if old: s='stepped: temperature %+.2f density %+.2f | '%(100/H/sec*((a-old[0])*(R+old[1])/2*W).sum(),100/H/sec*((R-old[1])*(a+old[0])/2*W).sum())
    print(n,s+'stored rates now: temperature %+.2f density %+.2f sum %+.2f (background %+.2f) | cells at the temperature bound %d, coldest excess %.0f C, hottest at %.1f km %d N %d E'%(*now,sum(now),bg,(t>=10-1e-9).sum(),a.min()*273.15,i[0]*.5,45-i[1],i[2]+245))
    old=a,R
