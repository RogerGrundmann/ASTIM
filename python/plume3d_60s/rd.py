import mmap,numpy as np
P='/home/roger/SynologyDrive/Cloudstation_Notebook/ASTIM/python/output_%s-66/[66Ma_Golonka.xyz]_Yuc_panorama_%d.vts'
def rd(it,names,run=None):
    # run: name of the run; without it the 20 km runs (fixsign to step 500, then plume60)
    o={}
    with open(P%(run or('fixsign' if it<=500 else 'plume60'),it),'rb') as f:
        m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
        for n in names:
            a=m.find(b'Name="%s" '%n.encode()); a=m.find(b'>',a)+1; b=m.find(b'</DataArray>',a); x=np.array(m[a:b].split(),np.float32); o[n]=x.reshape(361,181,-1)
    return o
