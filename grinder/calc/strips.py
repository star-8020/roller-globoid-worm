"""Exact strips: every strip is one ruling of the worm groove = one fixed pin on the cradle."""
from pin_path import *
NQ=121; qe=np.linspace(-p.wrap,p.wrap,NQ); FX=np.array([trace(np.zeros(8),q0) for q0 in qe]); HX=FX.min(0)
nf=np.array([1.]); tp=2*np.pi/d.z2
def rol(nphi=60,wrap=p.wrap):
    j=np.arange(-6,7); b=d.fill*d.D/p.r1; h=np.radians(d.half); kk=np.arange(-int(h/b)-2,int(h/b)+3); out=[]
    for x in np.arange(nphi)/nphi:
        t=(j+x)*tp; al=kk[None]*b+np.mod(p.ratio*t/2,b)[:,None]; T=np.broadcast_to(t[:,None],al.shape); Q=T+al/p.ratio; ok=(np.abs(al)<=h)&(np.abs(Q)<=wrap); J=np.broadcast_to(j[:,None],al.shape)
        out.append((T[ok],Q[ok],p.r1*np.sin(al[ok]),J[ok]))
    return out
RO=rol()
def tq(G,ew=None,et=None,full=False,ro=None):
    f=RI((qe,z),FX-G); T=[];N=[]
    for t,Q,zz,j in (ro or RO):
        g=f(np.stack([Q,zz],-1))
        if ew is not None: g=g+ew(Q)[:,None]
        if et is not None: g=g+et[j+6][:,None]
        l=k*np.clip(g.min()+dref-g,0,None)**(10/9); T.append(l.sum()*ct); N.append((l.sum(1)>.05*Q0).sum())
    return (np.array(T) if full else (round(float(min(T))),round(float(np.mean(T))),round(float(np.mean(N)),1)))
def sets(G): e=(G-HX); return e.max()*1e3
if __name__=="__main__":
    am=FX.argmin(0); print("exact: which strip makes the flank, deg\n",np.degrees(qe[am[::6,2]]).round(1))
    print("full envelope",tq(HX)); print("one pin q=15",sets(FX[-1]),tq(FX[-1]))
    e=(FX[-1]-HX)*1e3; print("hump by z",[(round(z[i],1),round(e[i].max(),1)) for i in range(18,36,1)])
    idx=range(48,120,3)
    for n in (1,2,3):
        r=min((-tq(FX[[120]+list(c)].min(0))[0],c) for c in itertools.combinations(idx,n)) if n<3 else min((sets(FX[[120]+list(c)].min(0)),c) for c in itertools.combinations(idx,n))
        G=FX[[120]+list(r[1])].min(0); print(n+1,"places",np.degrees(qe[list(r[1])]).round(2),"resid",round(sets(G),2),tq(G))
