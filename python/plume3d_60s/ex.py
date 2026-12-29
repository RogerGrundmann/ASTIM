# fields for build.py: ex.py FOLDER [RUN PREFIX]   (without RUN the 20 km runs as e<step>.npz)
import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from rd import rd
run,pre=(sys.argv[2:4] if len(sys.argv)>3 else (None,'e'))
def one(it):
    d=rd(it,['temperature','dust','u_pert','v_pert','w_pert']+(['topography'] if it==500 else []),run); np.savez(f'{sys.argv[1]}/{pre}{it}.npz',**d); return it,{k:(v.shape,float(v.max())) for k,v in d.items()}
if __name__=='__main__':
    with ProcessPoolExecutor(5) as p:
        for r in p.map(one,range(100,1001,100)): print(r)
