from pitch import *; import pickle
st,r,o=pickle.load(open('pitch_old.pkl','rb')); print(np.round(r[:,0]).astype(int))
i=r[:,0].argsort()[:3]
f=old(); 
for k in i:
    Pp,U,q,ff,x=o[k]; X=Pp.mean(1); print(k,round(x*57.3,2),[(X[j].round(1).tolist(),round(q[j],2),round(ff[j],1)) for j in np.where(q>.03)[0]])
for st in (st,): 
    f.step=st; r=solve(f,nph=90); print('old',say(r),np.sort(r[:,0])[:12].round())
Hi=f.Hi
from scipy.interpolate import RegularGridInterpolator as RI
H=f.H.copy(); d2=np.abs(np.diff(H,2,axis=0)); print('rough',np.nanmax(d2,axis=0)[::6].round(4))
