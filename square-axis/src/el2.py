import store
from elast import *; from concurrent.futures import ProcessPoolExecutor
E_=(np.array([200,148,0,.1,16,20.1,19.9,27,27.]),(16,32,5.,14.4,-1,0.),'V',0)
def cand():
    L=lambda fn,k: store.load(fn)[k]; c={'E':(E_,1),'F':(L('tp.pkl',4)[1],1),'G':(L('i2.pkl',0),2)}
    for fn in('c1.pkl','c2.pkl'):
        try: R=store.load(fn)
        except Exception: continue
        for r in R: c['R%d z%d %s'%(r['RO'],r['z1'],r['row'])]=((r['v'],r['C'],'V',0),2 if r['row'][:2]=='2r' else 1)
    try:
        for r in sum([store.load(q_) for q_ in('c3.pkl','c4.pkl','c5.pkl')],[]): c['R%d z%d %s z2%d t%.2f'%(r['RO'],r['z1'],r['row'],r['z2'],r['tap'])]=((r['v'],r['C'],'V',0),2 if r['row'][:2]=='2r' else 1)
    except Exception: pass
    return c
def job(a):
    n,(q,rows),d0,nph=a; s,o=study(q,d0,nph=nph,rows=rows); f=s.f; return n,d0,dict(T=o[:,0].mean(),p5=np.percentile(o[:,0],5),n=o[:,1].mean(),nmin=o[:,1].min(),n1=np.nanmean(o[:,2]),K=np.nanmean(o[:,3]),n0=o[:,4].mean(),N0=o[:,5].mean(),prof=s.prof,rpm=f.rpm,rout=f.rout,rin=f.rin,x=max(abs(f.x0),abs(f.x1)),a=f.a,vm=f.vm)
if __name__=="__main__":
    c=cand(); names=eval(sys.argv[1]); d=[float(x) for x in sys.argv[2].split(',')]; J=[(n,c[n],e,int(sys.argv[3])) for n in names for e in d]
    with ProcessPoolExecutor(4) as ex:
        for n,e,r in ex.map(job,J): print('%-26s d0 %2.0f um | T2000 %.0f/%.0f, rollers %.1f (min %d) | at 1000 N m: %.1f rollers, K %.0f | at rest %.1f | rpm %.0f worm D %.0f L %.0f a %.0f | t %.1f %.1f %.1f'%(n,e*1e3,r['T'],r['p5'],r['n'],r['nmin'],r['n1'],r['K'],r['n0'],r['rpm'],2*r['rout'],2*r['x'],r['a'],*r['prof']),flush=True)
