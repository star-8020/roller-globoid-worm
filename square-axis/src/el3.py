import store
from el2 import *
if __name__=="__main__":
    R=store.load(sys.argv[1]); J=[('%d: z%d %s z2=%d'%(k,r['z1'],r['row'],r['z2']),((r['v'],r['C'],'V',0),2 if r['row'][:2]=='2r' else 1),float(d),int(sys.argv[2])) for k,r in enumerate(R) for d in sys.argv[3].split(',')]
    if len(sys.argv)>4: c=cand(); J+=[(n,c[n],float(d),int(sys.argv[2])) for n in sys.argv[4].split(',') for d in sys.argv[3].split(',')]
    with ProcessPoolExecutor(4) as ex:
        for n,e,r in ex.map(job,J): print('%-22s d0 %2.0f | T2000 %.0f/%.0f n %.1f (min %d) | 1000 N m: n %.1f K %.0f | rest %.1f N %.0f | rpm %.0f D %.0f L %.0f a %.0f rin %.0f | t %.1f %.1f %.1f'%(n,e*1e3,r['T'],r['p5'],r['n'],r['nmin'],r['n1'],r['K'],r['n0'],r['N0'],r['rpm'],2*r['rout'],2*r['x'],r['a'],r['rin'],*r['prof']),flush=True)
