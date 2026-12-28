# Score run_heat.sh from the restart files.
import numpy as np,os
import score_dt as S,score_imp as I,score_smooth as Q
core=Q.ang<3; e=1e-9
def line(run,n):
    q=I.load(run,n); t,r,u=q['t'],q['r'],q['u']; med=lambda a:np.median(a[...,:-1],-1,keepdims=True)
    p=((1+r)*t)/((1+med(r))*med(t)); a=p[1:40]; b=np.unravel_index(a.argmax(),a.shape); wind=max(np.abs(q[k]).max() for k in'uvw')
    cap=(int((t>=10-e).sum()+(t<=.1+e).sum()+(r<=-.5+e).sum()+(r>=10-e).sum()),int(sum((np.abs(q[k])>=5-e).sum() for k in'uvw')),int(sum((np.abs(q[k])>=1000-e).sum() for k in S.F[6:])))
    far=Q.far
    print('%-5s %4.1f s pressure x%.2f (%.1f km), lowest x%.2f | T %.0f..%.0f C r %.3f..%.3f | u %.0f..%.0f m/s, core mean by height 1 5 10 15 19 km'%(run,n*(.0606 if run=='hp1h' else .1212),a.max(),(b[0]+1)*.5,a.min(),t.min()*273.15-273.15,t.max()*273.15-273.15,r.min(),r.max(),u.min()*330,u.max()*330),np.round([u[i][core].mean()*330 for i in(2,10,20,30,38)],1),
      '| bounds %d %d %d, highest rate %.1f | noise r %.3f u %.3f | far r min %.4f u %.4f'%(*cap,max(np.abs(q[k]).max() for k in S.F[6:]),Q.noise(r),Q.noise(u),r[:,far].min(),Q.R(u[1:40][:,far])*330))
if __name__=='__main__':
    for run,ns in(('hpq',(50,250)),('hp0',(50,100,150,200,250)),('hp1',(50,100,150,200,250)),('hp1h',(100,200,300,400,500))):
        for n in ns:
            if os.path.exists(I.P%(run,n)): line(run,n)
            else: print(run,n,'missing')
