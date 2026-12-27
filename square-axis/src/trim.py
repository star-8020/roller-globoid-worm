import store
from cm2 import *
for nm,fn,k in (('F','h1.pkl',2),('G','i2.pkl',0)):
    v,c,ty,_=store.load(fn)[k]
    for cut in (0,1,2,3):
        w=v.copy(); w[5]-=cut; w[6]-=cut; f=build(w,c); o=f.run(240,seed=5); print(nm,'cut %d deg each end'%cut,say(f,o))
