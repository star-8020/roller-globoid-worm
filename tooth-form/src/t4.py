from opt3 import *; import time
for x in (dict(nz=29,nth=33,ns=31),dict(nz=41,nth=53,ns=61),dict(nz=57,nth=105,ns=101)):
    v=(11.1,d(3.10),24.2,17,43,147.); c,_=generated(200,147.,20,v[1],d(v[0]),d(v[2]),1,10.4,zmax=31); t=time.time(); m=Mesh(c,200,147.,20,40,v[1],d(17),d(43),4,10.4,56,**x); o=discrete(m,nph=30); print(o[:,0].min(),o[:,0].mean(),o[:,1].min(),o[:,1].mean(),o[:,2].min(),o[:,2].mean(),time.time()-t)
