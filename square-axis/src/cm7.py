import store
import cm2; from cm2 import *; c0=cm2.cost3; MODE=sys.argv[1]
def c1(v,c,ty,R,**kw):
    x=c0(v,c,ty,R,**kw)
    if x<999:
        f=build(np.clip(v,LB,UB),c,nt=4,ns=4); x+=max(0,f.rout-100)*60
        if MODE=='in': x+=max(0,v[0]-95)*60+max(0,v[1]+c[3]/2+1-150)*200
    return x
cm2.cost3=c1
if MODE=='in':
    import gen
    class FI(gen.F):
        def __init__(s,*a,**k): super().__init__(*a,**k); s.taper=-s.taper      # ring teeth point inwards
    opt.F=FI
if __name__=="__main__":
    J=[];k=0
    for z1,z2,D,L in eval(sys.argv[2]):
        for s in ([[60,140,2,3,4,14,16,25,25],[60,140,-2,-3,-4,14,16,25,25],[40,140,2,3,-4,14,16,25,25],[80,140,2,-3,8,14,16,25,25]] if MODE=='in' else [[228,149,-5,1,3,20,19,30,27],[230,149,-5,-3,2,17,23,30,24]]):
            for sd in ((1,-1) if MODE=='in' else (-1,)): J.append((s,(z2/z1,z2,D,L,sd,0.),'V',30.,.5 if MODE=='in' else .25,70,k)); k+=1
    with ProcessPoolExecutor(4) as ex: Q=sorted(ex.map(cm3,J),key=lambda q:q[3])
    store.dump(Q,sys.argv[3]+'.pkl')
    for q in Q[:6]: show(q,120)
