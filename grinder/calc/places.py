from strips import *
def P(l): return FX[[int(round((x+15)*4)) for x in l]].min(0)
for l in [(15,10.5,6),(15,6),(15,12,9),(15,12,9,6),(15,10,5),(15,9),(15,8),(15,9.75,3.75),(15,9,3),(15,11,7,3),(15,6,-3)]: print(l,round(sets(P(l)),1),tq(P(l)))
print("place error"); rng=np.random.default_rng(0)
i=[120,100,80]
for e in (1,2,3,5): 
    r=[tq(np.min([FX[a_]+x for a_,x in zip(i,np.r_[0,rng.uniform(-e,e,2)/1e3])],0))[0] for _ in range(10)]; print(e,"um: mean/min torque",np.mean(r).round(),min(r))
