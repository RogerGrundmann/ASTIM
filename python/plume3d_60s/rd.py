import mmap,re,numpy as np
P='/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output_%s-66/[66Ma_Golonka.xyz]_Yuc_panorama_%d.vts'
def rd(it,names,pts=False):
    o={}
    with open(P%('fixsign' if it<=500 else 'plume60',it),'rb') as f:
        m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ); pos={}
        for n in names:
            a=m.find(b'Name="%s" '%n.encode()); a=m.find(b'>',a)+1; b=m.find(b'</DataArray>',a); x=np.array(m[a:b].split(),np.float32)
            nc=x.size//(41*181*361); o[n]=(x.reshape(361,181,41,nc) if nc>1 else x.reshape(361,181,41))
        if pts: a=m.find(b'<Points>'); a=m.find(b'>',m.find(b'<DataArray',a))+1; b=m.find(b'</DataArray>',a); o['pts']=np.array(m[a:b].split(),np.float32).reshape(361,181,41,3)
    return o
