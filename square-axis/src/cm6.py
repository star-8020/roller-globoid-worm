import store
import cm2; from cm2 import *; c0=cm2.cost3; RO=float(sys.argv[3])
def c1(v,c,ty,R,**kw):
    x=c0(v,c,ty,R,**kw)
    if x<999: x+=max(0,build(np.clip(v,LB,UB),c,nt=4,ns=4).rout-RO)*60
    return x
cm2.cost3=c1
if __name__=="__main__":
    R0=float(sys.argv[1]); it=int(sys.argv[4]); J=[]; k=0
    for z1,z2,D,L,g in eval(sys.argv[2]):
        for ty,S in (('V',[[215,147,2,3,14,16,18,25,25],[215,147,-2,-3,14,16,18,25,25]]),('E',[[205,142,8,28,12,16,10,22,28],[205,142,-8,28,12,16,10,28,22],[205,142,8,-28,12,10,16,22,28],[205,142,-8,-28,12,10,16,28,22]])):
            if ty not in sys.argv[6]: continue
            for s in S: J.append((s,(z2/z1,z2,D,L,-1,g),ty,R0,.6,it,k)); k+=1
    t=time.time(); Q=[]
    with ProcessPoolExecutor(4) as ex:
        for q in ex.map(cm3,J): Q.append(q)
    best={}
    for q in Q:
        kk=(q[1],q[2],np.sign(q[0][3])); 
        if kk not in best or q[3]<best[kk][3]: best[kk]=q
    Q=sorted(best.values(),key=lambda q:q[3]); store.dump(Q,sys.argv[5]+'.pkl'); print(len(J),'time',time.time()-t)
    for q in Q: show(q,120)
