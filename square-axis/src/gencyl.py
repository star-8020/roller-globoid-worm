"""General contact count for a roller worm: any place of the worm relative to the wheel, any roller direction.
Tooth coordinates (tangential, radial, axial). World = Wh(th).X, Wh = rotation by -th about the wheel axis z. Worm axis e=(cos g,0,sin g) through (0,a,0).
The worm raceway is the trace of one straight line (roller axis) held to the tooth while both turn; the tooth is the envelope of that worm."""
import numpy as np
from numba import njit
E2=206e3/.91/2
KL=44./2/np.pi     # lead per radian of worm turn
@njit(cache=True)
def toT(xw,th,a):                        # world -> tooth
    c=np.cos(th); s=np.sin(th); return np.array([xw[0]*c-xw[1]*s, xw[0]*s+xw[1]*c, xw[2]])
@njit(cache=True)
def toW(x,th):
    c=np.cos(th); s=np.sin(th); return np.array([x[0]*c+x[1]*s, -x[0]*s+x[1]*c, x[2]])
@njit(cache=True)
def carry(x,q,th,a,cg,sg,i):
    """tooth point x present at wheel angle q, frozen to the worm, seen from the tooth at th"""
    X=x.copy(); X[0]+=i*KL*q; X[1]-=a; w=i*(th-q); c=np.cos(w); s=np.sin(w); d=X[0]*cg+X[2]*sg
    cr=np.array([-sg*X[1], sg*X[0]-cg*X[2], cg*X[1]])
    Y=X*c+cr*s; Y[0]+=cg*d*(1-c); Y[2]+=sg*d*(1-c); Y[1]+=a
    return toT(Y,th,a)
@njit(cache=True)
def vel(x,th,a,cg,sg,i):
    X=toW(x,th); Y=X.copy(); Y[1]-=a; cr=np.array([-sg*Y[1], sg*Y[0]-cg*Y[2], cg*Y[1]])*i
    cr[0]-=X[1]; cr[1]+=X[0]; return toT(cr,th,a)
@njit(cache=True)
def cross3(a,b): return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
@njit(cache=True)
def frame(r,z0,th0,beta,side,a,cg,sg,i):
    P=np.array([0.,r,z0]); v=vel(P,th0,a,cg,sg,i); t=v/np.sqrt((v**2).sum())
    X=toW(P,th0); X[1]-=a; d=X[0]*cg+X[2]*sg; X[0]-=d*cg; X[2]-=d*sg; X/=np.sqrt((X**2).sum()); q=toT(X,th0,a); q-=t*(q*t).sum(); q/=np.sqrt((q**2).sum()); m=cross3(t,q)
    u=np.cos(beta)*q+np.sin(beta)*m; n=cross3(t,u)*side; return P,t,u,n
@njit(cache=True,inline='always')
def cs(x0,x1,x2,cq,sq,cw,sw,ct,st,a,cg,sg,i):
    X=x0+i*KL*np.arcsin(sq); Y=x1-a; Z=x2; d=(X*cg+Z*sg)*(1-cw)
    A=X*cw-sg*Y*sw+cg*d; B=Y*cw+(sg*X-cg*Z)*sw+a; C=Z*cw+cg*Y*sw+sg*d
    return A*ct-B*st,A*st+B*ct,C
@njit(cache=True)
def field(P,t,u,n,a,cg,sg,i,lo,hi,s0,s1,W,nt,ns,nw):
    th=np.linspace(lo,hi,nt); S=np.linspace(s0,s1,ns); w=np.linspace(-W,W,nw); h=np.full((nt,ns,nw),np.nan); j0=int(np.argmin(np.abs(S)))
    for k in range(nt):
        ct=np.cos(th[k]); st=np.sin(th[k])
        for m in range(nw):
            for dr in (1,-1):
                q=th[k]; y=w[m]; j=j0 if dr==1 else j0-1
                pq=q;py=y; first=True
                while 0<=j<ns:
                    ok=False; q1=q;y1=y
                    if not first: q1=2*q-pq; y1=2*y-py
                    for _ in range(8):
                        x0=P[0]+y1*u[0]; x1=P[1]+y1*u[1]; x2=P[2]+y1*u[2]; w1=i*(th[k]-q1)
                        X0,X1,X2=cs(x0,x1,x2,np.cos(q1),np.sin(q1),np.cos(w1),np.sin(w1),ct,st,a,cg,sg,i); e1=1e-6; w2=i*(th[k]-q1-e1)
                        Y0,Y1,Y2=cs(x0,x1,x2,np.cos(q1+e1),np.sin(q1+e1),np.cos(w2),np.sin(w2),ct,st,a,cg,sg,i)
                        Z0,Z1,Z2=cs(x0+u[0],x1+u[1],x2+u[2],np.cos(q1),np.sin(q1),np.cos(w1),np.sin(w1),ct,st,a,cg,sg,i)
                        d0=X0-P[0]; d1=X1-P[1]; d2=X2-P[2]; fs=d0*t[0]+d1*t[1]+d2*t[2]-S[j]; fw=d0*u[0]+d1*u[1]+d2*u[2]-w[m]; hv=d0*n[0]+d1*n[1]+d2*n[2]
                        A=((Y0-X0)*t[0]+(Y1-X1)*t[1]+(Y2-X2)*t[2])*1e6; B=(Z0-X0)*t[0]+(Z1-X1)*t[1]+(Z2-X2)*t[2]; C=((Y0-X0)*u[0]+(Y1-X1)*u[1]+(Y2-X2)*u[2])*1e6; D=(Z0-X0)*u[0]+(Z1-X1)*u[1]+(Z2-X2)*u[2]; de=A*D-B*C
                        if abs(de)<1e-9: break
                        dq=(fs*D-B*fw)/de; dy=(A*fw-C*fs)/de; dq=max(-.03,min(.03,dq)); q1-=dq; y1-=dy
                        if abs(dq)<1e-7 and abs(dy)<1e-5: ok=True; break
                    if not ok or abs(y1)>W+6: break
                    pq=q;py=y; q=q1;y=y1; first=False
                    if lo<=q<=hi:
                        x0=P[0]+y*u[0]; x1=P[1]+y*u[1]; x2=P[2]+y*u[2]; w1=i*(th[k]-q); X0,X1,X2=cs(x0,x1,x2,np.cos(q),np.sin(q),np.cos(w1),np.sin(w1),ct,st,a,cg,sg,i); h[k,j,m]=(X0-P[0])*n[0]+(X1-P[1])*n[1]+(X2-P[2])*n[2]
                    j+=dr
    return th,S,w,h
@njit(cache=True)
def envel(h,nt,ns,nw):
    H=np.full((ns,nw),np.nan)
    for j in range(ns):
        for m in range(nw):
            b=-1e9;kb=-1
            for k in range(nt):
                if h[k,j,m]==h[k,j,m] and h[k,j,m]>b: b=h[k,j,m]; kb=k
            if kb<0: continue
            if 0<kb<nt-1 and h[kb-1,j,m]==h[kb-1,j,m] and h[kb+1,j,m]==h[kb+1,j,m]:
                g0=h[kb-1,j,m]; g2=h[kb+1,j,m]; de=2*b-g0-g2
                if de>1e-12: b=b+(g0-g2)**2/8/de
            H[j,m]=b
    return H
@njit(cache=True)
def load(P,t,u,n,a,cg,sg,i,z2,lo,hi,S,w,H,h,D,L,step,Rmax,nph,p0,rnd,err):
    ql=p0**2*np.pi*D/2/E2; Q0=ql*L; dl=7.68e-5*Q0**.9/L**.8; nv=7; ks=Q0/dl**(10/9)/nv; tp=2*np.pi/z2; out=np.zeros((nph,6)); ds=S[1]-S[0]; dw=w[1]-w[0]; NM=900
    for p in range(nph):
        x=(p+.5)/nph*tp; G=np.empty((NM,nv)); Lv=np.zeros((NM,nv)); c=0; F=np.zeros((NM,nv,3)); k=np.ceil((lo-x)/tp); tn=np.zeros(NM)
        while k*tp+x<=hi:
            th=k*tp+x; k+=1; off=(i*th/2+rnd[p]*step)%step; hit=0; e_=err[int(k)%len(err)]
            for m in range(-60,61):
                psi=m*step+off; q=th-psi/i
                if q<lo or q>hi or c>=NM or abs(psi)>1.75: continue
                anyv=False
                for v in range(nv):
                    y=((v+.5)/nv-.5)*L; X=carry(P+y*u,q,th,a,cg,sg,i); d=X-P; fs=((d*t).sum()-S[0])/ds; fw=((d*u).sum()-w[0])/dw; G[c,v]=1e3
                    if fs<0 or fw<0 or fs>len(S)-1 or fw>len(w)-1: continue
                    R=np.sqrt(X[0]**2+X[1]**2)
                    if R>Rmax: continue
                    # quadratic interpolation (3 x 3)
                    j=min(max(int(fs+.5),1),len(S)-2); l=min(max(int(fw+.5),1),len(w)-2); fx=fs-j; fy=fw-l
                    a0=.5*fx*(fx-1);a1=1-fx*fx;a2=.5*fx*(fx+1);b0=.5*fy*(fy-1);b1=1-fy*fy;b2=.5*fy*(fy+1)
                    A3=(a0,a1,a2); B3=(b0,b1,b2); own=(d*n).sum(); hh=own; kb=-1; prev=np.nan; nK=h.shape[0]; val=np.empty(nK)
                    for kk in range(nK):
                        sm=0.
                        for r_ in range(3):
                            for c_ in range(3): sm+=h[kk,j-1+r_,l-1+c_]*A3[r_]*B3[c_]
                        val[kk]=sm
                        if sm==sm and sm>hh: hh=sm; kb=kk
                    if kb>0 and kb<nK-1 and val[kb-1]==val[kb-1] and val[kb+1]==val[kb+1]:
                        de=2*hh-val[kb-1]-val[kb+1]
                        if de>1e-12: hh+=(val[kb-1]-val[kb+1])**2/8/de
                    else: kb=max(kb,0)
                    if H[j,l]!=H[j,l]: continue
                    r0=(H[j+1,l]-H[j-1,l])/2; c0=(H[j,l+1]-H[j,l-1])/2
                    hs=r0/ds if r0==r0 else 0.; hw=c0/dw if c0==c0 else 0.
                    N=n-hs*t-hw*u; N/=np.sqrt((N**2).sum()); G[c,v]=(hh-(d*n).sum())*(N*n).sum()+e_; Lv[c,v]=N[0]*X[1]-N[1]*X[0]; F[c,v]=N; anyv=True
                if anyv: tn[c]=k; c+=1
        sg_=0.
        for j in range(c):
            for v in range(nv): sg_+=Lv[j,v]
        sg_=1. if sg_>=0 else -1.
        M=1e9
        for j in range(c):
            for v in range(nv):
                if G[j,v]<1. and Lv[j,v]*sg_>5.: M=min(M,(dl+G[j,v])/(Lv[j,v]*sg_))
        if M>1e8: continue
        T=0.;n1=0;n2=0; tot=0.
        for j in range(c):
            sm=0.
            for v in range(nv):
                if G[j,v]<1. and Lv[j,v]*sg_>5.:
                    e=M*Lv[j,v]*sg_-G[j,v]
                    if e>0: qv=ks*e**(10/9); sm+=qv; T+=qv*Lv[j,v]*sg_/1e3; tot+=qv
            if sm>.05*Q0: n1+=1
            if sm>.3*Q0: n2+=1
        out[p,0]=T*sg_; out[p,1]=n1; out[p,2]=n2; out[p,3]=c; out[p,4]=M; out[p,5]=tot
    return out
class F:
    def __init__(s,a,i,z2,r,z0,th0,beta,side,lo,hi,s0,s1,D=4.,L=10.4,gdeg=0.,Rmax=160.,nt=None,ns=None,nw=7,LR=None,gap=.1):
        d=np.radians; s.__dict__.update(a=a,i=float(i),z2=z2,D=D,L=L,Rmax=Rmax,lo=d(lo),hi=d(hi),r=r,z0=z0,th0=d(th0),beta=d(beta),side=float(side)); s.cg,s.sg=np.cos(d(gdeg)),np.sin(d(gdeg)); s.LR=LR or (L+2.9 if L>16 and D<=4 else L+1.4)
        s.P,s.t,s.u,s.n=frame(r,z0,d(th0),d(beta),float(side),a,s.cg,s.sg,s.i); up=s.u if s.u[1]>0 else -s.u; s.taper=up[0]*np.sign(s.n[0])   # >0: tooth gets thinner towards its tip
        nt=nt or int((hi-lo)/.5)+1; ns=ns or max(5,int((s1-s0)/2.)+1); s.th,s.S,s.w,s.h=field(s.P,s.t,s.u,s.n,a,s.cg,s.sg,s.i,s.lo,s.hi,float(s0),float(s1),L/2+2.5,nt,ns,nw); s.H=envel(s.h,nt,ns,nw)
        qs=np.zeros(1); sp=[]; s.vm=0
        for q in qs:
            for y in (-s.LR/2,0,s.LR/2):
                v=vel(s.P+y*s.u,q,a,s.cg,s.sg,s.i)/s.i; ax=s.u; sp.append(np.linalg.norm(v-(v@ax)*ax)); 
                if y==0: s.vm=max(s.vm,sp[-1]*s.i)
        s.step=(D+gap)/min(sp); s.rpm=4000/s.vm*60/2/np.pi
        W=[toW(s.P+y*s.u,q) for q in qs for y in(-s.LR/2,s.LR/2)]; W=np.array(W); W[:,1]-=a; ex=W[:,0]*s.cg+W[:,2]*s.sg; rw=np.sqrt((W**2).sum(1)-ex**2); s.rin,s.rout,s.x0,s.x1=rw.min(),rw.max(),ex.min(),ex.max()
    def run(s,nph=24,p0=2000.,seed=1,err=None):
        rnd=np.zeros(nph) if seed is None else np.random.default_rng(seed).random(nph); err=np.zeros(1) if err is None else err
        return load(s.P,s.t,s.u,s.n,s.a,s.cg,s.sg,s.i,s.z2,s.lo,s.hi,s.S,s.w,s.H,s.h,s.D,s.L,s.step,s.Rmax,nph,p0,rnd,err)
def say(f,o): T=np.abs(o[:,0]); return "T mean %.0f p5 %.0f min %.0f | loaded %.1f min %.0f, >30%% %.1f | rpm %.0f | worm r %.0f-%.0f x %.0f..%.0f"%(T.mean(),np.percentile(T,5),T.min(),o[:,1].mean(),o[:,1].min(),o[:,2].mean(),f.rpm,f.rin,f.rout,f.x0,f.x1)
if __name__=="__main__":
    import time
    for nm,k in dict(present=(200,20,40,148,0.,.1,16.,1,-15,15,-24.5,24.5),presentB=(200,20,40,148,0.,.1,16.,-1,-15,15,-24.5,24.5)).items():
        f=F(*k); t=time.time(); f=F(*k); o=f.run(40); print(nm,say(f,o),round(time.time()-t,3))
    for sd in (1,-1):
        for b in(16,-16):
            f=F(200,16,32,148,0,.1,b,sd,-20,20,-27,27,D=5.,L=14.4); print('E',sd,b,say(f,f.run(40)))
            f=F(200,20,40,147.5,0,36.,b/2,sd,24,43,-30,30,gdeg=3.4); print('tilt pin z0=0',sd,b/2,say(f,f.run(40)))
