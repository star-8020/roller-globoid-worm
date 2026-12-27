import store
import pickle,genk,elk,sys,numpy as np
idx,k=int(sys.argv[1]),float(sys.argv[2]); r=store.load('c7.pkl')[idx]; v,c=r['v'],r['C']; a,rr,z0,th0,b,dl,dh,s0,s1=v
f=genk.F(a,c[0],c[1],rr,z0,th0,b,c[4],th0-dl,th0+dh,-s0,s1,D=c[2],L=c[3],kap=k)
elk.build=lambda x,C: f
s,o=elk.study((v,c),.008,nph=6)
print(k,'T2000 %.0f/%.0f n %.1f K %.0f rest %.1f'%(o[:,0].mean(),np.percentile(o[:,0],5),o[:,1].mean(),np.nanmean(o[:,3]),o[:,4].mean()))
