import store
import cm2t; from cm2t import *
def go(J):
    tap,s,k=J; cm2t.TAP=tap; c0=cm2t.cost3
    def c1(v,c,ty,R,**kw):
        x=c0(v,c,ty,R,**kw)
        if x<999: x+=max(0,build(np.clip(v,LB,UB),c,nt=4,ns=4).rout-100)*60
        return x
    v0=np.array(s,float); es=cma.CMAEvolutionStrategy(np.zeros(9),.35,dict(seed=k+1,popsize=12,maxiter=70,verbose=-9)); C=(12.,36,5.,14.4,-1,0.); es.optimize(lambda y:c1(v0+SC*y,C,'V',30.)); v=np.clip(v0+SC*es.result.xbest,LB,UB); return tap,(v,C,'V',es.result.fbest)
if __name__=="__main__":
    J=[(t,s,k+4*i) for i,t in enumerate((.1,.15,.2,.27)) for k,s in enumerate(([230,150,-6,-1,t*57,19,21,30,28],[222,148,-3,3,t*57,18,20,27,27]))]
    with ProcessPoolExecutor(4) as ex: Q=list(ex.map(go,J))
    store.dump(Q,'tp.pkl')
    for t,q in Q: print('taper',t,end=' '); show(q,240)
