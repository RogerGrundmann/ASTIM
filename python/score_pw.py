# Score run_pw.sh: which part of the corrected background strengthens the sinking air at the centre (step 500)?
import os; from score_plumebal import rd
A,B=rd('plume60h30')['wind'],rd('plumebal')['wind']; print('mean vertical wind at the centre to 5 km: none of the four %.2f, all four %.2f m/s, difference %.2f'%(A,B,B-A))
for x,t in dict(noder='without use_coriolis_derivatives',nostart='without use_coriolis_start_rates',nobal='without use_vertical_balance and use_balanced_boundary').items():
    if not os.path.exists(f'output_pw_{x}-66/[66Ma_Golonka.xyz]_Yuc_panorama_500.vts'): print(t,'- no result yet'); continue
    d=rd('pw_'+x); s=(B-d['wind'])/(B-A); print('%-55s %.2f m/s, share of the difference %+.0f %%: %s | dust reach %.2f top %.1f'%(t,d['wind'],100*s,'main cause' if s>=.5 else 'contributes' if s>=.25 else 'not the cause',d['reach'],d['top']),'' if d['fin'] else 'NOT FINITE')
