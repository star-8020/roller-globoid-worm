"""The loops that do NOT carry the torque: when do their rollers stop rolling and skid?  Torque, speed, preload.
python3 skid.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
import circuit
from multiprocessing import Pool
def one(pre):
    f = '%s/A1_pre%d.npz' % (os.path.dirname(sys.argv[1]) or '.', round(pre*1e3))
    if not os.path.exists(f):
        c = circuit.path(); base = load(os.path.dirname(sys.argv[1])+'/A1.npz'); dl, tab, X, ct = circuit.loads(c, (0., 200., 300., 400., 500., 600., 765.), pre=pre); base.update(torques=np.array(list(tab)), N=np.array(list(tab.values())), X=np.array(list(X.values()))); np.savez_compressed(f, **base)
    return f
CASES = [(12, T, 660., {}) for T in (-200., -300., -400., -500., -600.)]+[(12, -765., v, {}) for v in (330., 200.)]+[(p, -765., 660., {}) for p in (16, 20, 24)]+[(12, -765., 660., dict(cover=1.)), (12, -765., 660., dict(mu_t=.08))]
def job(a):
    p, T, v, kw = a; c = load(one(p/1e3)); t = 9 if v > 500 else 6; return a, measure(simulate(c, 158, rpm=v, torque=T, turns=t, warm=3, **kw), c)
if __name__ == '__main__':
    with Pool(4) as q:
        q.map(one, (.012, .016, .020, .024)); out = []
        for o in q.imap(job, CASES): out.append(o); print(o[0], end=' '); show({k: o[1][k] for k in 'flow noload slip_pct use45 drag Fmean F99 Fmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
