"""The worm ground with a pin of constant direction against the ruling assumed in the model."""
from pin_diameter import *
s=np.radians(np.linspace(-15,15,61)); X,U=path("worm",np.array([0,r2,0.]),frame(p,0.)[2],s); P0,_,u,n=frame(p,s); M=rx(P0[:,None]+Y[None,:,None]*u[:,None]-O,-20*s[:,None]*np.ones((1,7)))
ds=np.linspace(-.01,.01,81); S=s[:,None]+ds; X,U=path("worm",np.array([0,r2,0.]),frame(p,0.)[2],S); N=np.cross(U,np.gradient(X,axis=1)); N/=np.linalg.norm(N,axis=-1,keepdims=True)
W=M[:,:,None]-X[:,None]; U=U[:,None]; N=N[:,None]; Q=W-(W*U).sum(-1,keepdims=True)*U; i=np.linalg.norm(Q,axis=-1).argmin(-1); e=np.take_along_axis((W*N).sum(-1),i[...,None],-1); print("difference of the two groove middle surfaces: %.2f..%.2f um"%(e.min()*1e3,e.max()*1e3))
