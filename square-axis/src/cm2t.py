"""Square axis. Two layouts: V = both load directions in one groove around the waist; E = one direction at each worm end. Room for teeth, threads and rollers is enforced."""
import store
TAP=.03
import opt; from opt import *; from concurrent.futures import ProcessPoolExecutor
def extra(f,ty,LR,D,z2):
    ux=abs(f.u[0])*LR; nx=max(.15,abs(f.n[0])); p=2*np.pi*f.r/z2; th=max(5.4,3.5+ux)      # mid-height thickness of tooth and of thread: at least 5.4, tip at least 3.5
    need=2*D/nx+2*th if ty=='V' else D/nx+1.5+2*max(5.6,3.5+ux)
    return p-need
def metrics(f,o):
    T=np.abs(o[:,0]).mean(); N=o[:,5].mean(); return N*f.vm/T/1e3, T*1e3/(N*f.r)     # loss number, share of the push that turns the wheel
def cost3(v,c,ty,R0,nph=36,rmin=30.):
    pen=((np.maximum(0,LB-v)+np.maximum(0,v-UB))/SC).sum()*400; v=np.clip(v,LB,UB)
    if v[5]+v[6]<8: return 1e3+pen
    pen+=max(0,v[7]+v[8]-60)*30+max(0,v[5]+v[6]-40)*40
    lo=v[3]-v[5];hi=v[3]+v[6]
    if ty=='E': pen+=max(0,6-max(lo,-hi))*60
    try: f=build(v,c,nt=int((v[5]+v[6])/.7)+2,ns=int((v[7]+v[8])/3)+3); o=f.run(nph)
    except Exception: return 1e3+pen
    T=np.abs(o[:,0])
    if not np.isfinite(T).all() or T.mean()<1: return 1e3+pen
    pen+=max(0,TAP-f.taper)*8000+max(0,rmin-f.rin)*40+max(0,f.rout-112)*20+max(0,max(abs(f.x0),abs(f.x1))-120)*10+max(0,f.x1-f.x0-130)*10+max(0,-extra(f,ty,f.LR,f.D,f.z2))*150
    _,sh=metrics(f,o)
    return -(T.mean()+np.sort(T)[:2].mean())/2*min(1.,f.rpm/R0)**1.5*min(1,sh/.5)+pen
def cm3(J):
    v0,c,ty,R0,sg,it,sd=J; v0=np.array(v0,float); es=cma.CMAEvolutionStrategy(np.zeros(9),sg,dict(seed=sd+1,popsize=12,maxiter=it,verbose=-9)); es.optimize(lambda y:cost3(v0+SC*y,c,ty,R0)); v=np.clip(v0+SC*es.result.xbest,LB,UB); return v,c,ty,es.result.fbest
def show(q,n=60):
    v,c,ty,f_=q; f=build(v,c); o=f.run(n); ls,sh=metrics(f,o); print(round(f_),ty,'z2',c[1],'i %.3g'%c[0],'D%g L%g'%(c[2],c[3]),np.round(v,1).tolist(),c[4],'\n    ',say(f,o),'| loss %.1f push share %.2f room %.1f teeth %.1f'%(ls,sh,extra(f,ty,f.LR,f.D,f.z2),(f.hi-f.lo)/2/np.pi*f.z2),flush=True)
if __name__=="__main__":
    R0=float(sys.argv[1]); out=sys.argv[2]; J=[]
    V0=[[205,142,0,2,25,14,18,15,30],]; E0=[[200,140,-12,28,30,10,12,20,25],]; k=0
    for z1,z2 in [(2,32),(2,28),(2,24),(3,36),(3,42),(2,40)]:
        for D,L in [(5.,14.4),(4.,12.4)]:
            for ty,S in (('V',V0),('E',E0)):
                if ty=='V' and z2>36: continue
                for s in S: J.append((s,(z2/z1,z2,D,L,1,0.),ty,R0,.6,90,k)); k+=1
    t=time.time(); Q=[]
    with ProcessPoolExecutor(4) as ex:
        for q in ex.map(cm3,J): Q.append(q); show(q)
    store.dump(Q,out); print('time',time.time()-t)
