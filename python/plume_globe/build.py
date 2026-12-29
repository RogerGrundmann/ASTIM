# data.json for the globe page: slices at 83 W of output_plume60h30-66 (steps 100..1000), dust surfaces and coastlines of ../plume3d_60s
import json,base64,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
b64=lambda a:base64.b64encode(a.tobytes()).decode(); q8=lambda x,a,b:b64(np.clip(np.round((x-a)/(b-a)*255),0,255).astype(np.uint8))
old=json.load(open('../plume3d_60s/data.json')); out=dict(nj=181,ni=61,k=277,k0=old['k0'],j0=old['j0'],land=old['land'],times=[])
for t in old['times']:
    r=vtk.vtkDataSetReader(); r.SetFileName('../output_plume60h30-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%t['it']); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData()
    g=lambda k:vtk_to_numpy(p.GetArray(k)).reshape(61,181).T.astype(float); w,d=g('u_pert'),g('dust'); assert w.shape==(181,61)
    out['times'].append(dict(s=t['s'],dtop=t['dtop'],dreach=t['dreach'],mid=t['mid'],w=q8(w,-10,10),d=q8(np.log10(np.maximum(d,1e-3)),-3,3),dust=t['S']['dust']))
    print(t['it'],'u_pert %.1f..%.1f'%(w.min(),w.max()),'dust max %.0f'%d.max(),'highest rising air >1 m/s: %.1f km'%(np.nonzero((w>1).any(0))[0].max()*.5))
json.dump(out,open('data.json','w'),separators=(',',':'))
import os; print(os.path.getsize('data.json')/1e6,'MB')
