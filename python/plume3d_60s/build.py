# surfaces and cuts of ASTIM output_plumebal3d-66 (steps 100..1000, top at 30 km, corrected background) for the 3D page:
# ex.py FOLDER plumebal3d h, then build.py FOLDER, then mkpage.py
import sys,numpy as np,json,base64,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
la=np.radians(90-np.arange(181)); lo=np.radians(np.arange(361)); b0,l0=np.radians(15),np.radians(275)
ang=np.degrees(np.arccos(np.clip(np.sin(la)[None]*np.sin(b0)+np.cos(la)[None]*np.cos(b0)*np.cos(lo[:,None]-l0),-1,1)))
K0,K1,J0,J1=210,341,10,141; b64=lambda a:base64.b64encode(a.tobytes()).decode()
def iso(f,val):
    im=vtk.vtkImageData(); nk,nj,ni=f.shape; im.SetDimensions(ni,nj,nk); im.GetPointData().SetScalars(numpy_to_vtk(f.ravel().astype(np.float32),deep=1))
    c=vtk.vtkFlyingEdges3D(); c.SetInputData(im); c.SetValue(0,val); c.ComputeNormalsOff(); c.Update(); p=c.GetOutput()
    if not p.GetNumberOfPoints(): return None
    P=vtk_to_numpy(p.GetPoints().GetData()); T=vtk_to_numpy(p.GetPolys().GetConnectivityArray()).astype(np.uint16 if len(P)<65536 else np.uint32); assert len(P)<65536
    return dict(p=b64(np.round(P*100).astype(np.int16)),t=b64(T),n=len(P))
out=dict(nj=J1-J0,ni=int(np.load(f'{sys.argv[1]}/h500.npz')['dust'].shape[2]),k0=K0,j0=J0,times=[],cutlat=[],cutlon=[])
for it in range(100,1001,100):
    d=np.load(f'{sys.argv[1]}/h{it}.npz'); box=(slice(K0,K1),slice(J0,J1)); T=d['temperature']; dT=T-np.median(T[:-1],0,keepdims=True); w=d['u_pert']; q=d['dust']; pad=lambda f:f[box]
    S=dict(dust=iso(np.log10(np.maximum(pad(q),1e-6)),0.),core=iso(np.log10(np.maximum(pad(q),1e-6)),np.log10(20)),hot=iso(pad(dT),100.),up=iso(pad(w),1.5),down=iso(-pad(w),1.5))
    s=np.sqrt(d['u_pert']**2+d['v_pert']**2+d['w_pert']**2)[:-1]; M=(q[:-1]>1); a=ang[:-1]; A=np.cos(la)[None]
    r=lambda i:np.array([(w[:-1,:,i]*A)[(a>=x)&(a<x+2)].sum()/np.broadcast_to(A,a.shape)[(a>=x)&(a<x+2)].sum() for x in range(0,30,2)])
    mid=(w[:-1,:,1:11]*A[...,None])[a<4].sum()/(np.broadcast_to(A,a.shape)[a<4].sum()*10); R=r(20)
    out['times'].append(dict(it=it,s=round(it*.001*20000/330,1),tmax=round(float(T.max())),vmax=round(float(s.max()),1),dreach=round(float(a[M.any(2)].max()),1),dtop=float(np.nonzero(M)[2].max()*.5),hottop=float(np.nonzero(dT[:-1]>100)[2].max()*.5),hotreach=round(float(a[(dT[:-1]>100).any(2)].max()),1),dustmax=round(float(q.max())),mid=round(float(mid),1),ring10=[int(R.argmax())*2+1,round(float(R.max()),1)],S=S))
    f=lambda x,lo_,hi:b64(np.clip(np.round((x-lo_)/(hi-lo_)*255),0,255).astype(np.uint8))
    for nm,sl in(('cutlat',lambda x:x[275,J0:J1]),('cutlon',lambda x:x[K0:K1,75])): out[nm].append(dict(w=f(sl(w),-20,20),t=f(np.sqrt(np.maximum(sl(dT),0)),0,30),d=f(np.log10(np.maximum(sl(q),1e-3)),-3,3)))
topo=np.load(f'{sys.argv[1]}/h500.npz')['topography']; land=(topo[...,:2]>0).any(2)[:360]; out['land']=[''.join('1' if land[k,j] else '0' for k in range(360)) for j in range(181)]
json.dump(out,open('data.json','w'),separators=(',',':'))
for t in out['times']: print({k:v for k,v in t.items() if k!='S'},{k:(v['n'] if v else 0) for k,v in t['S'].items()})
import os; print(os.path.getsize('data.json')/1e6,'MB')
