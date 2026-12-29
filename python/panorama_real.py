# Converts an ASTIM panorama file (flat box of grid indices) to the true sphere, as panorama_real_coordinates
# (default) does in the model: km, x to 0 deg longitude, y to 90 deg east, z to the north pole, wind vectors turned.
# The original is kept. usage: panorama_real.py FILE.vts [earth | globe [N]]    -> FILE_real.vts, with globe FILE_globe.vts
#   earth: for runs with use_earth_radius (ground 6371 km from the centre), otherwise 20 km
#   globe: DISPLAY ONLY, not the model's proportions: degrees drawn on a globe of 6371 km, heights stretched N times
#          (default 50). For a 20 km planet 1 deg (350 m in the model) is then drawn 111 km wide.
# FILE may be a flat file or, for globe, one the model wrote on the true sphere.
import sys,os,mmap,re,numpy as np,vtk
from vtk.util.numpy_support import numpy_to_vtk
def convert(name,ground=20.,dh=.5,tag='_real'):
    new=name[:-4]+tag+'.vts'; assert name.endswith('.vts') and not os.path.exists(new),new+' exists'
    g=vtk.vtkStructuredGrid()
    with open(name,'rb') as f:
        m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ); im,jm,km=map(int,re.search(rb'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"',m).groups()); end=m.find(b'<Points>'); g.SetDimensions(im,jm,km); i=m.find(b'>',m.find(b'<DataArray',end))+1; sphere=float(m[i:i+200].split()[2])>0   # first point: pole of the ground, or 0 0 0 in a flat file
        if sphere and tag=='_real': sys.exit('already on the true sphere: '+name)
        th=np.radians(180./(jm-1)*np.arange(jm))[None,:,None]; ph=np.radians(360./(km-1)*np.arange(km))[:,None,None]
        st,ct,sp,cp=np.sin(th),np.cos(th),np.sin(ph),np.cos(ph); R=(ground+dh*np.arange(im))[None,None]; o=np.ones((km,jm,im))
        turn=lambda up,south,east:np.stack([(up*st+south*ct)*cp-east*sp,(up*st+south*ct)*sp+east*cp,(up*ct-south*st)*o],-1).reshape(-1,3).astype(np.float32)
        back=lambda x,y,z:((x*cp+y*sp)*st+z*ct,(x*cp+y*sp)*ct-z*st,y*cp-x*sp)   # sphere axes to up, south, east
        tp=np.clip(th,np.radians(.25),np.radians(179.75)); s=R*np.sin(tp)   # pole points .25 deg off the axis: cells without volume give ParaView warnings
        P=vtk.vtkPoints(); P.SetData(numpy_to_vtk(np.stack([s*cp*o,s*sp*o,R*np.cos(tp)*o],-1).reshape(-1,3).astype(np.float32),deep=1)); g.SetPoints(P); a=0
        while True:
            a=m.find(b'<DataArray',a)
            if a<0 or a>end: break
            b=m.find(b'>',a)+1; e=m.find(b'</DataArray>',b); h=bytes(m[a:b]); n=re.search(rb' Name="([^"]+)"',h).group(1).decode(); x=np.array(m[b:e].split(),np.float32); a=e
            if x.size==3*o.size: y=np.moveaxis(x.reshape(km,jm,im,3),-1,0); x=turn(*(back(*y) if sphere else y))
            v=numpy_to_vtk(x,deep=1); v.SetName(n); g.GetPointData().AddArray(v)
    g.GetPointData().SetActiveVectors('Velocity'); w=vtk.vtkXMLStructuredGridWriter(); w.SetFileName(new); w.SetInputData(g); w.SetDataModeToBinary()   # inline data: VTK 9.1 here cannot read appended data
    assert w.Write()==1; return new
if __name__=='__main__':
    o=sys.argv[2:]
    if o and o[0]=='globe': print(convert(sys.argv[1],6371.,.5*float(o[1] if len(o)>1 else 50),'_globe'))
    else: print(convert(sys.argv[1],6371. if 'earth' in o else 20.))
