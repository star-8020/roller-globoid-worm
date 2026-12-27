from opt3 import *; import pickle,sys
LB=np.array([0,-.2,5,5,24,143,-14.]); UB=np.array([35,.2,50,24,47,149.5,14.]); SC6=np.array([5,.01,6,3,4,1.2,4.])
def mk(v,k,full=False):
    a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v
    c,_=generated(a,r2,i,g,d(b),d(t0),1,L,zmax=min(w/2+abs(zc)+1,.93*(a-r2*np.cos(d(t0)))))
    return Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,zc=zc,**(dict(nz=25,nth=31,ns=31) if not full else dict(nz=45,nth=61,ns=71)))
def ev6(v,k,full=False,tip=.3):
    a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v; q=np.maximum(0,LB-v)+np.maximum(0,v-UB); pen=float((q/SC6*np.array([1,1,1,1,1,1,1])).sum())*300
    if pen>1500: return 1e4+pen
    pen+=max(0,tip-tipT(b,hi,r2,z2,D,L+2.8))*400+max(0,hi-lo-34)*50
    try: o=discrete(mk(v,k,full),nph=20 if not full else 60)
    except Exception: return 1e4+pen
    if not np.isfinite(o).all(): return 1e4
    return o if full else -(o[:,0].min()+.3*o[:,0].mean())+pen
def st(a,i,s):
    lo,hi=[(16,40),(12,34),(18,44)][s]; r2=146.5; mid=d((lo+hi)/2); r=a/r2-np.cos(mid); ph=np.arctan2(r,np.sin(mid)); b0=np.degrees(ph-mid); g0=np.cos(d(b0))*np.sin(mid)/(i*r*(a/r2)*np.sin(ph)); return np.array([b0-3,g0*1.05,(lo+hi)/2-5,lo,hi,r2,0.])
def job6(J):
    k,s,x0,it=J; x0=st(k[0],k[1],s) if x0 is None else x0; S=SC6.copy(); S[1]*=20/k[1]
    es=cma.CMAEvolutionStrategy(np.zeros(7),.45,dict(seed=s+1,popsize=12,maxiter=it,verbose=-9)); es.optimize(lambda y: ev6(x0+S*y,k)); return k,x0+S*es.result.xbest,es.result.fbest
def show6(k,v):
    o=ev6(v,k,True); a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v
    print(f"a{a} i{i:.2f} z{z2} D{D} L{L} w{w} | b{b:.2f} skew{np.degrees(g):.3f} t0 {t0:.2f} range {lo:.1f}-{hi:.1f} r2 {r2:.2f} zc {zc:.1f} | T {o[:,0].min():.0f}/{o[:,0].mean():.0f} rollers {o[:,1].min():.0f}/{o[:,1].mean():.1f} (>30% {o[:,2].min():.0f}/{o[:,2].mean():.1f}) threadtip {tipT(b,hi,r2,z2,D,L+2.8):.1f} rpm {4000/np.hypot(i*(a-r2*np.cos(d(hi))),r2)*30/np.pi:.0f} worm {2*r2*np.sin(d(hi)):.0f} long",flush=True); return o
SETS=dict(A=[(200,20,40,4,10.4,56),(190,20,40,4,10.4,56),(180,20,40,4,10.4,56),(190,40/3,40,4,10.4,56)],B=[(190,25,50,4,10.4,56),(190,16,48,4,10.4,56),(190,16,32,5,14.4,56),(190,20,40,5,10.4,56)],C=[(190,20,40,4,10.4,44),(190,20,40,4,10.4,70),(190,40,40,4,10.4,56),(210,20,40,4,10.4,56)])
if __name__=="__main__":
    K=SETS[sys.argv[1]]; out={}
    with ProcessPoolExecutor(4) as ex:
        for k,v,f in ex.map(job6,[(k,s,None,40) for s in (0,1) for k in K]):
            if k not in out or f<out[k][1]: out[k]=(v,f)
    for k in out: show6(k,out[k][0])
    pickle.dump(out,open(f'best6{sys.argv[1]}.pkl','wb'))
