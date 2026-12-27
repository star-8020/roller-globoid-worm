import numpy as np,cma,sys,pickle,time,warnings; warnings.filterwarnings('ignore'); from gen import *
# v = a,r,z0,th0,beta,lo-off,hi-off,s0,s1  (window offsets relative to th0)
def build(v,c,**kw):
    a,r,z0,th0,b,dl,dh,s0,s1=v; i,z2,D,L,sd,g=c; return F(a,i,z2,r,z0,th0,b,sd,th0-dl,th0+dh,-s0,s1,D=D,L=L,gdeg=g,**kw)
LB=np.array([0,100,-90,-60,-89,0,0,3,3.]);UB=np.array([260,157,90,60,89,30,30,40,40.]); SC=np.array([12,6,12,10,12,4,4,8,8.])
def cost(v,c,full=False,rmin=30.,nph=16):
    pen=(np.maximum(0,LB-v)+np.maximum(0,v-UB))/SC; pen=pen.sum()*400
    v=np.clip(v,LB,UB)
    if v[5]+v[6]<8: return 1e3+pen
    pen+=max(0,v[7]+v[8]-60)*30+max(0,v[5]+v[6]-40)*40
    try:
        f=build(v,c,nt=int((v[5]+v[6])/.7)+2,ns=int((v[7]+v[8])/3)+3); o=f.run(nph)
    except Exception: return 1e3+pen
    T=np.abs(o[:,0]); 
    if not np.isfinite(T).all(): return 1e3+pen
    pen+=max(0,rmin-f.rin)*40+max(0,f.rout-112)*20+max(0,max(abs(f.x0),abs(f.x1))-125)*10+max(0,f.x1-f.x0-130)*10
    return -(T.mean()+np.sort(T)[:2].mean())/2+pen
def rep(v,c,n=60): f=build(np.clip(v,LB,UB),c); o=f.run(n); return say(f,o)
def cm(J):
    v0,c,sg,it,sd=J[:5]; fix=J[5] if len(J)>5 else {}
    def f(y):
        v=v0+SC*y
        for k,x in fix.items(): v[k]=x
        return cost(v,c)
    es=cma.CMAEvolutionStrategy(np.zeros(9),sg,dict(seed=sd+1,popsize=12,maxiter=it,verbose=-9)); es.optimize(f); v=v0+SC*es.result.xbest
    for k,x in fix.items(): v[k]=x
    return np.clip(v,LB,UB),c,es.result.fbest
