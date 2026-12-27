from final import *; import pickle
f=Form(**P); f.table(); f.za=-14.; r,o=solve(f,nph=60,keep=True); print(say(r)); pickle.dump((r,o),open('final_r.pkl','wb')); pickle.dump(f.H,open('final_H.pkl','wb'))
Pp=np.concatenate([x[0][x[2]>.02] for x in o]); Rr=np.hypot(Pp[...,0],Pp[...,1]); Z=Pp[...,2]
for z in range(-30,31,6):
    m=np.abs(Z-z)<3; print(z,m.sum(),(Rr[m].min().round(1),Rr[m].max().round(1)) if m.any() else '')
b1=np.array([0,-1.,0]); b2=np.cross(f.e,b1); W=Pp-f.O; rw=np.hypot(W@b1,W@b2); x=W@f.e
print('rho range',rw.min(),rw.max(),'x',x.min(),x.max())
for q in (24,30,36,43): 
    p=Wh(np.radians(q))@(f.C+np.array([-6.,0,6])[:,None]*f.u).T; p=p.T-f.O; print(q,'tip/pitch/floor radius',np.hypot(p@b1,p@b2).round(2),'x',(p@f.e).round(2))
