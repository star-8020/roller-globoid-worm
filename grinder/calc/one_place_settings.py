from strips import *
from scipy.optimize import differential_evolution
from concurrent.futures import ProcessPoolExecutor
RO2=rol(24)
SC=np.array([1.,.0,1.,20.,20.,8.,8.,2.])
def mk(v,q0=None):
    try: G=trace(np.asarray(v)*SC,q0)
    except Exception: return None
    if not np.isfinite(G).all() or np.abs(G-HX).max()>1.5: return None
    return G-(G-HX).max()          # phase shifted so that it never stands proud of the envelope
def cost(v):
    G=mk(v)
    if G is None: return 0.
    t=tq(G,full=True,ro=RO2); return -(t.min()+.2*t.mean())
def run(s):
    r=differential_evolution(cost,[(-1,1)]*8,maxiter=60,popsize=8,seed=s,init='sobol',tol=1e-6); return r.fun,r.x
if __name__=="__main__":
    print("zero settings, shifted:",tq(mk(np.zeros(8))))
    with ProcessPoolExecutor(4) as ex:
        for f,x in ex.map(run,range(4)): print(round(f),(x*SC).round(3),tq(mk(x)),flush=True)
