"""Very slow turning (15 rpm of the worm = 0.75 rpm of the table) with fewer rollers, and with raceway ends that let go gently.  python3 slow.py OUT.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import *
import circuit
from multiprocessing import Pool
D = os.path.dirname(sys.argv[1]) or '.'; B = load(D+'/A1.npz')
def one(e):
    f = D+'/A1_ends%d.npz' % round(e*1e3)
    if e and not os.path.exists(f):
        c = circuit.path(); b = dict(B); dl, tab, X, ct = circuit.loads(c, (0., 765.), ends=e); b.update(torques=np.array(list(tab)), N=np.array(list(tab.values())), X=np.array(list(X.values()))); np.savez_compressed(f, **b)
    return f if e else D+'/A1.npz'
S = dict(rpm=15., turns=1.6, warm=.5, k=1e4, dt=2e-6); M = dict(rpm=60., turns=3., warm=1., k=1e4, dt=2e-6)
CASES = [(n, 0., S) for n in (130, 140, 148, 154)]+[(n, .012, v) for n in (154, 162) for v in (S, M)]+[(n, .02, v) for n in (154, 162) for v in (S, M)]+[(154, 0., M), (162, 0., M)]
def job(a): n, e, v = a; c = load(one(e)); return a, measure(simulate(c, n, how='random', seed=1, **v), c)
if __name__ == '__main__':
    with Pool(4) as q:
        q.map(one, (0., .012, .02)); out = []
        for e in (0., .012, .02): c = load(one(e)); N = c['N'][list(c['torques']).index(765.)]; print('ends %.3f mm: hardest pressed roller %.0f N, %.0f MPa' % (e, N.max(), (N.max()/10.4*113.2e3/np.pi/2)**.5), flush=True)
        for o in q.imap(job, CASES): out.append(o); print(o[0][0], o[0][1], o[0][2]['rpm'], end=' '); show({k: o[1][k] for k in 'play flow force slip_pct use45 drag Fmean F99 Fmax lipmax gapmax'.split()}); pickle.dump(out, open(sys.argv[1], 'wb'))
