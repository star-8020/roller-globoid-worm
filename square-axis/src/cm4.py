import store
from cm2 import *
import cm2; c0=cm2.cost3
MODE=sys.argv[1]
def c1(v,c,ty,R,**kw):
    x=c0(v,c,ty,R,**kw)
    if MODE=='face': x+=max(0,45-abs(v[2]))*60+max(0,v[0]-150)*30
    if x<999: x+=max(0,build(np.clip(v,LB,UB),c,nt=4,ns=4).rout-100)*60
    return x
cm2.cost3=c1
if __name__=="__main__":
    k=0;J=[]
    if MODE=='face':
        for z1,z2,D,L in [(3,36,5.,14.4),(2,40,4.,12.4)]:
            for x in ([110,140,60,20,15,12,12,18,18],[130,140,-60,0,15,14,14,18,18],[70,140,60,-35,-15,12,12,18,18],[100,140,60,-25,30,12,12,18,18]):
                for sd in (1,-1): J.append((x,(z2/z1,z2,D,L,sd,0.),'V' if k%2 else 'E',30.,.7,70,k)); k+=1
        J=J[:8]+J[10:14:2]
    else:
        V0=[225,143,0,1,8,15,20,10,36]; E0=[218,138,-5,28,20,18,8,8,36]
        for ty,z1,z2,D,L,LR in [('V',3,36,4.,20.8,23.8),('E',3,36,4.,20.8,23.8),('E',4,48,4.,20.8,23.8),('V',4,48,4.,16.4,19.8)]: J.append((V0 if ty=='V' else E0,(z2/z1,z2,D,L,1,0.),ty,30.,.5,90,k)); k+=1
    t=time.time(); Q=[]
    with ProcessPoolExecutor(4) as ex:
        for q in ex.map(cm3,J): Q.append(q); show(q)
    store.dump(Q,MODE+'.pkl'); print('time',time.time()-t)
