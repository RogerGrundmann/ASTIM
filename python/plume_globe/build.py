# data.json for the globe page: slices at 83 W, steps 100..1000. Vertical wind = plume run with the corrected background
# (output_plumebal-66 to step 500, then output_plumebal60-66) minus the same run without the impact (output_plumebg-66).
# Dust slice from the plume run; 3D dust surfaces and coastlines from ../plume3d_60s (earlier run: the dust limit in the
# slice differs in at most 12 of 594 cells).
import json,base64,numpy as np,vtk
from vtk.util.numpy_support import vtk_to_numpy
b64=lambda a:base64.b64encode(a.tobytes()).decode(); q8=lambda x,a,b:b64(np.clip(np.round((x-a)/(b-a)*255),0,255).astype(np.uint8)); la=90-np.arange(181); c=(la>=11)&(la<=19); W=np.cos(np.radians(la[c]))[:,None]
def sl(run,n):
    r=vtk.vtkDataSetReader(); r.SetFileName('../output_%s-66/[66Ma_Golonka.xyz]_Yuc_zonal_277_%d.vtk'%(run,n)); r.ReadAllScalarsOn(); r.Update(); p=r.GetOutput().GetPointData(); return [vtk_to_numpy(p.GetArray(k)).reshape(61,181).T.astype(float) for k in('u','dust')]
old=json.load(open('../plume3d_60s/data.json')); out=dict(nj=181,ni=61,k=277,k0=old['k0'],j0=old['j0'],land=old['land'],times=[])
for t in old['times']:
    n=t['it']; u,d=sl('plumebal' if n<=500 else 'plumebal60',n); w=u-sl('plumebg',n)[0]
    mid=(w[c][:,1:11]*W).sum()/(W.sum()*10); front=np.nonzero((w[(la>=-20)&(la<=50)]>1).any(0))[0].max()*.5
    out['times'].append(dict(s=t['s'],mid=round(mid,1),front=front,w=q8(np.sign(w)*np.sqrt(np.minimum(abs(w)/10,1)),-1,1),d=q8(np.log10(np.maximum(d,1e-3)),-3,3),dust=t['S']['dust']))
    print(n,'wind %.1f..%.1f'%(w.min(),w.max()),'centre',out['times'][-1]['mid'],'front',front)
json.dump(out,open('data.json','w'),separators=(',',':'))
