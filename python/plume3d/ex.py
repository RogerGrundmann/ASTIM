from rd import *
import sys; it=int(sys.argv[1]); d=rd(it,['temperature','p_imp','r_imp','dust','u_pert','v_pert','w_pert','u']); np.savez(f'e{it}.npz',**d)
