"""4-start 40-tooth 10:1 square axis with sloped flanks; two-piece tilted worm (one direction per end) with 5 x 15.8 rollers, tilt free."""
import store
import cm2t; from cm2t import *
def go(J):
    kind,tap,s,C,k,R0=J; cm2t.TAP=tap; c0=cm2t.cost3; S=np.r_[SC,.8] if kind=='A' else SC
    def full(x): return np.clip(x[:9],LB,UB),(C[:5]+(float(np.clip(x[9],1.5,6.)),) if kind=='A' else C)
    def f(y):
        v,c=full(v0+S*y); ty='E' if kind=='A' else 'V'; x=c0(v0[:9]+SC*y[:9],c,ty,R0)
        if x<999:
            q=build(v,c,nt=4,ns=4); x+=max(0,q.rout-103)*60
            if kind=='A': x+=max(0,9-max(v[3]-v[5],-(v[3]+v[6])))*60
        return x
    v0=np.array(s,float); es=cma.CMAEvolutionStrategy(np.zeros(len(v0)),.4,dict(seed=k+1,popsize=12,maxiter=80,verbose=-9)); es.optimize(f); v,c=full(v0+S*es.result.xbest); return kind,tap,(v,c,'E' if kind=='A' else 'V',es.result.fbest)
if __name__=="__main__":
    J=[]; k=0
    if sys.argv[1]=='V':
        for z1,z2 in((4,40),):
            for t in(.1,.15,.2):
                for s in ([232,151,-6,-1,t*57,19,21,30,28],[228,149,-4,3,t*57,18,20,27,27]): J.append(('V',t,s,(z2/z1,z2,5.,14.4,-1,0.),k,40.)); k+=1
    else:
        for z1,z2 in((2,32),(3,36),(3,42)):
            for s in ([200,148,-14,30,20,10,11,35,20,4.],[200,147,3,-25,-15,15,12,37,20,3.]): J.append(('A',.03,s,(z2/z1,z2,5.,14.4,-1,3.),k,float(sys.argv[3]))); k+=1
    with ProcessPoolExecutor(4) as ex: Q=list(ex.map(go,J))
    store.dump(Q,sys.argv[2])
    for a,t,q in Q: print(a,'taper>=',t,'tilt %.2f'%q[1][5],end=' '); show(q,240)
