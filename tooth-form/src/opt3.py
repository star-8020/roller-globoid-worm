import sys; from opt1 import *; import cma
def tipT(b,hi,r2,z2,D,h=13.2,tip=3.):
    """thread tip width left when the worm must drop in along the centre line"""
    t=np.tan(d(b)); return (r2-h/2)*2*np.pi/z2-(tip+2*h*t)-D/np.cos(d(b))-max(0,h*(np.tan(d(hi))-t))-.5
SC=np.array([5,.012,6,3,4,1.5,  .03,.03,.03,.01,.01])
def build(v,k):
    a,i,z2,D,L,w,poly=k; b,g,t0,lo,hi,r2=v[:6]
    c,er=generated(a,r2,i,g,d(b),d(t0),1,L,zmax=w/2*1.1)
    if poly: c=c.copy(); c[2,0]+=v[6]; c[3,0]+=v[7]; c[4,0]+=v[8]; c[1,1]+=v[9]; c[2,1]+=v[10]
    return c
def ev3(v,k,full=False):
    a,i,z2,D,L,w,poly=k; b,g,t0,lo,hi,r2=v[:6]; pen=0
    for q,l,u in ((lo,6,22),(hi,26,45),(r2,144,149),(t0,lo-3,hi+3),(b,2,35)): pen+=max(0,l-q)*100+max(0,q-u)*100
    pen+=max(0,abs(g)-.2)*1e5
    if pen>1500: return 1e4+pen
    pen+=max(0,2.-tipT(b,hi,r2,z2,D,L+2.8))*400
    try:
        c=build(v,k); m=Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,**(dict(nz=27,nth=31,ns=31) if not full else dict(nz=57,nth=81,ns=81))); T,n,nt=m.bed(nph=18 if not full else 60)
    except Exception as e: return 1e4+pen
    if not np.isfinite(T.min()): return 1e4
    if full: return T.min(),T.mean(),n.min(),n.mean(),nt.mean(),m
    return -(T.min()+.3*T.mean())+pen
def job3(kk):
    k,seed,x0,it=kk; a,i,z2,D,L,w,poly=k; n=11 if poly else 6
    if x0 is None:
        lo,hi=[(12,35),(14,37),(10,33)][seed%3]; r2=147; mid=d((lo+hi)/2); r=a/r2-np.cos(mid); ph=np.arctan2(r,np.sin(mid)); b0=np.degrees(ph-mid); g0=np.cos(d(b0))*np.sin(mid)/(i*r*(a/r2)*np.sin(ph)); x0=np.array([b0-1,g0,[lo+5,hi-4,(lo+hi)/2][seed%3],lo,hi,r2]+[0]*5)[:n]
    x0=np.array(list(x0)+[0]*(n-len(x0)),float); s=SC[:n].copy(); s[1]*=20/i
    es=cma.CMAEvolutionStrategy(np.zeros(n),.5 if not poly else .25,dict(seed=seed+1,popsize=12,maxiter=it,verbose=-9)); es.optimize(lambda y: ev3(x0+s*y,k)); v=x0+s*es.result.xbest; return k,v,es.result.fbest
def show3(k,v):
    o=ev3(v,k,True); a,i,z2,D,L,w,poly=k; lo,hi,r2=v[3:6]
    print(f"a{a} i{i:.2f} z{z2} D{D} L{L} w{w} poly{poly} | b{v[0]:.2f} skew{np.degrees(v[1]):.3f} t0 {v[2]:.2f} range {lo:.1f}-{hi:.1f} r2 {r2:.2f} {np.round(v[6:],4)} | T {o[0]:.0f}/{o[1]:.0f} rollers {o[2]:.1f}/{o[3]:.1f} teeth {o[4]:.1f} threadtip {tipT(v[0],hi,r2,z2,D,L+2.8):.1f} rpm {4000/np.hypot(i*(a-r2*np.cos(d(hi))),r2)*30/np.pi:.0f}",flush=True); return o
