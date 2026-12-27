import store
import cm2; from cm2 import *
def job(sd):
    g=np.random.default_rng(sd); out=[]; t=time.time()
    while time.time()-t<50:
        z1,z2,D,L=[(2,32,5.,14.4),(3,36,5.,14.4),(4,48,5.,14.4),(3,42,4.,12.4)][g.integers(4)]; i=z2/z1
        v=np.array([g.uniform(20,240),g.uniform(115,152),g.uniform(-80,80),g.uniform(-50,50),g.uniform(-85,85),12,12,24,24]); c=(i,z2,D,L,int(g.choice([-1,1])),0.); ty='V' if abs(v[3])<16 else 'E'
        out.append((cost3(v,c,ty,30.,nph=8),v,c,ty,0))
    return out
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex: R=sum(ex.map(job,range(4)),[])
    R.sort(key=lambda r:r[0]); store.dump(R,'scan2.pkl'); print(len(R))
    for r in R[:16]: show((r[1],r[2],r[3],r[0]),24)
