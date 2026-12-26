"""Each half-worm leans on the thrust face of its own bushing. When does the idle loop let go, and what does the sliding cost?"""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from fewparts import Drive
def job(i):
    D = Drive(i=i, halves=True); p = D.setting("turn", .02); o = [f"ratio {i}, preload 33 % of Fw = {D.Fw:.0f} N"]
    for f in (0, .25, .5, 1.):
        _, a, b = D.balance("turn", p, .02, f*D.Fw); A, B = a.sum((1, 2))/D.Fw, b.sum((1, 2))/D.Fw
        t = f"   work load {f:.2f} Fw: thrust on the two bushing faces {A.mean():.2f} and {B.mean():.2f} Fw (idle side min {B.min():.2f})"
        if f:
            for mu in (.1, .05, .02): L = (A.mean()+B.mean())/f*mu*20*i/75 + .46/1*mu*15*i/75 + .004*(A.mean()+B.mean())/f*25*i/75; t += f"; efficiency at mu {mu}: {100/(1+L):.0f} %"
        o.append(t)
    lo, hi = .1, 3.
    for _ in range(25):
        f = (lo+hi)/2; b = D.balance("turn", p, .02, f*D.Fw)[2].sum((1, 2)).min()/D.Fw; lo, hi = (f, hi) if b > .01 else (lo, f)
    o.append(f"   idle loop first lets go at {f:.2f} Fw"); return "\n".join(o)
if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        for r in ex.map(job, (20, 30, 40)): print(r)
