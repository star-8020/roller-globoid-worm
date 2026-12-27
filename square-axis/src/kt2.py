import store
import pickle,genk,sys,numpy as np
idx,k=int(sys.argv[1]),float(sys.argv[2]); r=store.load('c7.pkl')[idx]; v,c=r['v'],r['C']; a,rr,z0,th0,b,dl,dh,s0,s1=v
print(idx,k,c,end=' ')
f=genk.F(a,c[0],c[1],rr,z0,th0,b,c[4],th0-dl,th0+dh,-s0,s1,D=c[2],L=c[3],kap=k); o=f.run(100); t=abs(o[:,0]); print(t.mean().round(),np.percentile(t,5).round(),o[:,1].mean().round(1),round(f.rpm,1))
