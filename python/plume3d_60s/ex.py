# fields for build.py, written to the folder given
import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from rd import rd
def one(it):
    d=rd(it,['temperature','dust','u_pert','v_pert','w_pert']+(['topography'] if it==500 else [])); np.savez(f'{sys.argv[1]}/e{it}.npz',**d); return it,{k:(v.shape,float(v.max())) for k,v in d.items()}
if __name__=='__main__':
    with ProcessPoolExecutor(3) as p:
        for r in p.map(one,range(100,1001,100)): print(r)
