"""40 + 40 touching balls, 20 mm: error of the 9 degree steps. Every upper ball sits between two lower balls (Hertz contacts)."""
import numpy as np
from scipy.optimize import minimize
d,N=20.,40; RP=d/2/np.sin(np.pi/N); H=d*np.sqrt(3)/2; Es=206e3/(1-.09)/2; K=4/3*Es*np.sqrt(d/4)
def ring(rng,gap,er,ez,dv):
    """gap: free play left round the ring, gathered at a few places; er, ez: radial and height scatter (mm)"""
    c=rng.normal(0,dv/2,N); j=rng.choice(N,3,replace=False); w=rng.dirichlet(np.ones(3))*gap; c[j]+=w; a=np.cumsum(c); a=a-np.arange(1,N+1)*a[-1]/N; a-=a.mean()
    return a,rng.uniform(-er,er,N),rng.uniform(-ez,ez,N)
def steps(lo,up,P,n=40):
    k=np.arange(N); al=2*np.pi*k/N; au=al+np.pi/N; ta=lambda a:np.stack([-np.sin(a),np.cos(a),0*a],-1); ra=lambda a:np.stack([np.cos(a),np.sin(a),0*a],-1); ez=np.array([0,0,1.])
    Lp=ra(al)*(RP+lo[1])[:,None]+ta(al)*lo[0][:,None]+ez*lo[2][:,None]; out=[]; x=np.zeros(6)
    for s in range(n):
        u=[np.roll(v,s) for v in up]; Up=ra(au)*(RP+u[1])[:,None]+ta(au)*u[0][:,None]+ez*(H+u[2])[:,None]
        def f(v):
            w=np.array([v[3]/100,v[4]/100,v[5]/100]); X=Up+v[:3]*1e-3+np.cross(w*1e-3,Up); e=0; g=np.zeros(6)
            for q in (Lp,np.roll(Lp,-1,0)):
                D=X-q; l=np.linalg.norm(D,axis=1); de=np.clip(d-l,0,None); F=K*de**1.5; e+=(K*de**2.5/2.5).sum(); fv=-(F/l)[:,None]*D; g[:3]+=fv.sum(0)*1e-3; g[3:]+=np.cross(Up,fv).sum(0)*1e-5
            return (e+P*v[2]*1e-3),g+np.array([0,0,P*1e-3,0,0,0])
        r=minimize(f,x,jac=True,method="BFGS",options=dict(gtol=1e-7,maxiter=400)); x=r.x; out.append(x[5]*1e-5)
    o=np.array(out); return (o-o.mean())*148e3
if __name__=="__main__":
    print("ball circle diameter %.3f mm, hub diameter %.3f mm, height between ball planes %.3f mm"%(2*RP,2*RP-d,H))
    for name,a in (("careful: play 5 um in all, radial +-2, height +-2",(.005,.002,.002)),("ordinary turning: play 20 um, radial +-5, height +-5",(.02,.005,.005)),("poor: play 60 um, radial +-10, height +-10",(.06,.01,.01))):
        for P in (3000.,8000.):
            q=[]; 
            for sd in range(3): rng=np.random.default_rng(sd); q.append(steps(ring(rng,*a,.0003),ring(rng,*a,.0003),P,20))
            q=np.array(q); print("%-52s clamp %4.0f N: step error at r 148, sd %.2f um, worst %.2f um"%(name,P,q.std(),np.abs(q).max()),flush=True)
