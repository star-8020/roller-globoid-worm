import sys; sys.argv=['x','wheel']; from bo import *
z,V=f.z,f.vv; H=f.H; D=g.H-H; ok=np.isfinite(H)&(np.abs(V)<8.3)[None]&(np.abs(z)<29)[:,None]; D=np.where(ok,D,0); print(N,'grid diff max/min',np.nanmax(D),np.nanmin(D)); 
i,j=np.unravel_index(np.nanargmax(np.abs(D)),D.shape); print('at z',z[i],'v',V[j]); print('n bad >.005',(np.abs(D)>.005).sum(),'of',ok.sum())
k=np.where((np.abs(D)>.01).any(1))[0]; print([(round(z[a],1),[(float(V[b]),round(float(D[a,b]),3)) for b in np.where(np.abs(D[a])>.01)[0]][:6]) for a in k][:20])
for v in(5.5,6.5): 
    j=np.argmin(abs(V-v)); print(v,'raw second diff around 0',np.diff(H[28:38,j],2).round(4)); print(H[28:38,j].round(3))
