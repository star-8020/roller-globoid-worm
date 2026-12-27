from base import *
import itertools
H=F.min(0)
# torque with flank G and unrelieved worm
dref,Q0=d0q0(d);k=Q0/dref**(10/9)/NR;ct=np.cos(p.pa)*np.cos(np.arctan(p.r2/(p.ratio*p.r1)))*p.r2/1e3
ro=rollers(d,p,False,60)
def torque(G,ew=None,et=None,tilt=None):
    res=F-G; f=RI((q,z),res); T=[];N=[]
    for i,(t,Q,zz,al) in enumerate(ro):
        g=f(np.stack([Q,zz],-1))
        if ew is not None: g=g+ew(Q,zz)
        if et is not None: g=g+et(np.round(t/(2*np.pi/d.z2)-i/60).astype(int))[:,None]
        l=k*np.clip(g.min()+dref-g,0,None)**(10/9);T.append(l.sum()*ct);N.append((l.sum(1)>.05*Q0).sum())
    return round(min(T)),round(np.mean(T)),round(np.mean(N),1)
if __name__=="__main__":
    print("dref um",dref*1e3)
    print("pure full envelope",torque(H))
    for c in [(),(100,),(108,),(92,108),(60,92,108)]:
        G=F[[120]+list(c)].min(0); print(c,torque(G))

    for extra in [()]+[(k,) for k in range(60,120,4)]:
        G=F[[120]+list(extra)].min(0); print([round(float(np.degrees(q[k])),1) for k in extra], "resid max",((G-H).max()*1e3).round(1))
    best=[]
    idx=range(40,120,4)
    for n in (2,3):
        r=min((((F[[120]+list(c)].min(0)-H).max()*1e3),c) for c in itertools.combinations(idx,n)); print(n+1,"positions",r[0].round(2),[round(float(np.degrees(q[k])),1) for k in r[1]])
