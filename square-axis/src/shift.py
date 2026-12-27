"""worm moved towards the wheel by s mm (negative: away from it): loaded rollers and torque, teeth taken as rigid, no preload"""
from conv import *
def go(a):
    n,s=a; f=Form2(n); f.table(); f.rnd=np.random.default_rng(1).random(60); f.dv=np.array([0,-s,0.]); f.om=np.zeros(3); r=solve(f,nph=60); return n,s,say(r)+' p5 %.0f'%np.percentile(r[:,0],5)
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as x:
        for o in x.map(go,[(n,s) for n in('E','F36','J','K','L') for s in(0.,.01,.03,-.01,-.03)]): print(*o,flush=True)
