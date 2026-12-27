"""Simple-grinder version: worm raceway = one pass of one pin (a line fixed to the tooth at z=z0) with pure 20:1 motion; tooth = envelope of that worm."""
from pins import *; import pickle,sys
def simp(v,k,full=False):
    u=v.copy(); u[6]=0.; m=mk(u,k,full); m=withpins(m,(v[6],)); G=m.G; bad=G>8; e=np.where(bad,-9,-G).max(0); e=np.where(e<-8,0,e); m.G=np.where(bad,9.,G+e[None]); m.e=e; return m
def evs(v,k,tip=.2):
    a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v; q=np.maximum(0,LB-v)+np.maximum(0,v-UB); pen=float((q/SC6).sum())*300
    if pen>1500: return 1e4+pen
    pen+=max(0,tip-tipT(b,hi,r2,z2,D,L+2.8))*400+max(0,hi-lo-34)*50+max(0,2*360/z2+1.-(hi-lo))*600
    try: o=discrete(simp(v,k),nph=30)
    except Exception: return 1e4+pen
    return -(o[:,0].min()+.3*o[:,0].mean())+pen if np.isfinite(o).all() else 1e4
def jobs(J):
    k,x0,s,it=J; S=SC6.copy(); es=cma.CMAEvolutionStrategy(np.zeros(7),.3,dict(seed=s+1,popsize=10,maxiter=it,verbose=-9)); es.optimize(lambda y: evs(x0+S*y,k)); return k,x0+S*es.result.xbest,es.result.fbest
if __name__=="__main__":
    k=(200,20,40,4,10.4,float(sys.argv[1])); B=np.array([9.5,d(3.25),25,18.5,42.5,147.5,0.])
    def rep(v): o=discrete(simp(v,k,True),nph=60); print('b%.2f skew %.3f t0 %.1f range %.1f-%.1f r2 %.2f z0 %.1f'%(v[0],np.degrees(v[1]),*v[2:]),'T %.0f/%.0f rollers %.0f/%.1f'%(o[:,0].min(),o[:,0].mean(),o[:,1].min(),o[:,1].mean()),flush=True)
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(jobs,[(k,np.array([[9.8,d(3.29),39,23.9,42.2,147,x],[11,d(3.04),35,22.3,39.9,148,-x]][s%2]),s,28) for s,x in enumerate((8,8,0,3))]))
    for _,v,f in R: rep(v)
    pickle.dump(R,open('bests%s.pkl'%sys.argv[1]+'','wb'))
