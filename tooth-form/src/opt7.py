from opt6 import *
def ev7(v,k,tip):
    a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v; q=np.maximum(0,LB-v)+np.maximum(0,v-UB); pen=float((q/SC6).sum())*300
    if pen>1500: return 1e4+pen
    pen+=max(0,tip-tipT(b,hi,r2,z2,D,L+2.8))*400+max(0,hi-lo-34)*50
    try:
        c,_=generated(a,r2,i,g,d(b),d(t0),1,L,zmax=min(w/2+abs(zc)+1,.93*(a-r2*np.cos(d(t0))))); m=Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,zc=zc,nz=33,nth=41,ns=45); o=discrete(m,nph=24)
    except Exception: return 1e4+pen
    return -(o[:,0].min()+.3*o[:,0].mean())+pen if np.isfinite(o).all() else 1e4
def job7(J):
    k,x0,s,it,tip,sg=J; S=SC6.copy(); S[1]*=20/k[1]
    es=cma.CMAEvolutionStrategy(np.zeros(7),sg,dict(seed=s+1,popsize=10,maxiter=it,verbose=-9)); es.optimize(lambda y: ev7(x0+S*y,k,tip)); return k,x0+S*es.result.xbest,es.result.fbest
if __name__=="__main__":
    k=(200,20,40,4,10.4,56); h=np.array([11.1,d(3.10),24.2,17,42,147.,0.]); x=np.array([10.08,d(3.349),24.05,14,41.4,147.3,1.0])
    J=[(k,h,0,55,.3,.2),(k,h,1,55,.3,.35),(k,x,2,55,.3,.25),(k,h,3,55,-1.5,.25)]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job7,J))
    for k,v,f in R: print(round(f),end=' '); show6(k,v)
    pickle.dump(R,open('best7.pkl','wb'))
