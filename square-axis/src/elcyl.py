"""Elastic, preloaded contact count: every roller slice (Palmgren), wheel tooth and worm thread bending (3-D bricks), both flanks, rollers oversize by d0."""
import store
import numpy as np,sys,pickle; import scipy.sparse as sp; from scipy.sparse.linalg import splu; from numba import njit; import gencyl as gen; from gencyl import carry,E2
from opt import build as _b
build=lambda F_,C: F_ if C is None else _b(F_,C)
@njit(cache=False)
def slices(P,t,u,n,a,cg,sg,i,lo,hi,S,w,h,L,step,Rmax,th,rn,nv,smax):
    ds=S[1]-S[0]; dw=w[1]-w[0]; out=[]; off=rn*step; nK=h.shape[0]; rid=0
    for m in range(-60,61):
        psi=m*step+off; q=th-psi/i
        if q<lo or q>hi or abs(psi)>1.75: continue
        rid+=1
        for v in range(nv):
            y=((v+.5)/nv-.5)*L; X=carry(P+y*u,q,th,a,cg,sg,i); d=X-P; fs=((d*t).sum()-S[0])/ds; fw=((d*u).sum()-w[0])/dw
            if fs<0 or fw<0 or fs>len(S)-1 or fw>len(w)-1 or np.sqrt(X[0]**2+X[1]**2)>Rmax: continue
            j=min(max(int(fs+.5),1),len(S)-2); l=min(max(int(fw+.5),1),len(w)-2); fx=fs-j; fy=fw-l
            A3=(.5*fx*(fx-1),1-fx*fx,.5*fx*(fx+1)); B3=(.5*fy*(fy-1),1-fy*fy,.5*fy*(fy+1)); own=(d*n).sum(); hh=own; kb=-1; val=np.empty(nK)
            for kk in range(nK):
                sm=0.
                for r_ in range(3):
                    for c_ in range(3): sm+=h[kk,j-1+r_,l-1+c_]*A3[r_]*B3[c_]
                val[kk]=sm
                if sm==sm and sm>hh: hh=sm; kb=kk
            if kb>0 and kb<nK-1 and val[kb-1]==val[kb-1] and val[kb+1]==val[kb+1]:
                de=2*hh-val[kb-1]-val[kb+1]
                if de>1e-12: hh+=(val[kb-1]-val[kb+1])**2/8/de
            g=hh-own
            if g>smax: continue
            out.append((float(rid),X[0],X[1],X[2],g,abs(n[0]*X[1]-n[1]*X[0])))
    return out
def plate(tf,H,W,nz=32,nh=12,nt=4):
    """tf(y): thickness at height y above the root. Mean normal displacement of the plate at grid nodes per unit normal load there."""
    E=206e3; nu=.3; z=np.linspace(-W/2,W/2,nz+1); y=np.linspace(0,H,nh+1); xi=np.linspace(-.5,.5,nt+1); X=np.stack(np.broadcast_arrays(xi[None,None]*tf(y)[None,:,None],y[None,:,None],z[:,None,None]),-1); idx=np.arange(X[...,0].size).reshape(X.shape[:3]); P=X.reshape(-1,3)
    c=[idx[a:nz+a,b:nh+b,d:nt+d].ravel() for a,b,d in((0,0,0),(0,0,1),(0,1,1),(0,1,0),(1,0,0),(1,0,1),(1,1,1),(1,1,0))]; el=np.stack(c,1); sg=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]); lam=E*nu/(1+nu)/(1-2*nu); mu=E/2/(1+nu); D=np.diag([lam+2*mu]*3+[mu]*3); D[:3,:3]+=lam*(1-np.eye(3)); g=1/np.sqrt(3); K=np.zeros((len(el),24,24)); Kua=np.zeros((len(el),24,9)); Kaa=np.zeros((len(el),9,9))
    def B(dN):
        m=dN.shape[2]; b=np.zeros((len(el),6,3*m)); dx,dy,dz=dN[:,0],dN[:,1],dN[:,2]; b[:,0,0::3]=dx;b[:,1,1::3]=dy;b[:,2,2::3]=dz;b[:,3,0::3]=dy;b[:,3,1::3]=dx;b[:,4,1::3]=dz;b[:,4,2::3]=dy;b[:,5,0::3]=dz;b[:,5,2::3]=dx; return b
    dn=lambda p: np.stack([sg[:,k]*np.prod([(1+sg[:,m]*p[m]) for m in range(3) if m!=k],0)/8 for k in range(3)]); J0=np.einsum('kn,enj->ekj',dn((0,0,0)),P[el]); d0=np.linalg.det(J0)
    for p in np.array(np.meshgrid(*[[-g,g]]*3)).reshape(3,-1).T:
        J=np.einsum('kn,enj->ekj',dn(p),P[el]); de=np.linalg.det(J); b=B(np.linalg.solve(J,np.broadcast_to(dn(p),(len(el),3,8)))); bi=B(np.linalg.solve(J0,np.broadcast_to(np.diag(-2*p),(len(el),3,3))))*(d0/de)[:,None,None]; w=np.abs(de)[:,None,None]; Db=np.einsum('kl,elj->ekj',D,b); Di=np.einsum('kl,elj->ekj',D,bi)
        K+=w*np.einsum('eki,ekj->eij',b,Db); Kua+=w*np.einsum('eki,ekj->eij',b,Di); Kaa+=w*np.einsum('eki,ekj->eij',bi,Di)
    K-=np.einsum('eia,eab,ejb->eij',Kua,np.linalg.inv(Kaa),Kua); dof=(3*el[:,:,None]+np.arange(3)).reshape(len(el),-1); G=sp.csc_matrix((K.ravel(),(np.repeat(dof,24,1).ravel(),np.tile(dof,(1,24)).ravel())),shape=(P.size,P.size)); base=np.unique(idx[:,0].ravel()); fr=np.setdiff1d(np.arange(P.size),(3*base[:,None]+np.arange(3)).ravel()); lu=splu(G[fr][:,fr]); N=(nz+1)*(nh+1); M=np.zeros((P.size,N)); r=3*idx.reshape(N,-1)
    for k in range(N): M[r[k],k]=1/(nt+1)
    U=np.zeros((P.size,N)); U[fr]=lu.solve(M[fr]); return z,y,M.T@U
def weights(z,y,Z,Y):
    nz,ny=len(z)-1,len(y)-1; a=np.clip((Z-z[0])/(z[-1]-z[0])*nz,0,nz-1e-9); b=np.clip(Y/y[-1]*ny,0,ny-1e-9); i,j=a.astype(int),b.astype(int); a-=i;b-=j; W=np.zeros((len(Z),(nz+1)*(ny+1))); k=np.arange(len(Z))
    for di,dj,w in((0,0,(1-a)*(1-b)),(1,0,a*(1-b)),(0,1,(1-a)*b),(1,1,a*b)): W[k,(i+di)*(ny+1)+j+dj]=w
    return W
class El:
    def __init__(s,q,HW=31.,nv=5,flex=True,inside=False):
        v,C,*_=q; f=s.f=build(v if C is None else np.asarray(v,float),C); s.nv=nv; nx=abs(f.n[0]); p=2*np.pi*f.r/f.z2; s.tm=(p-2*f.D/nx)/2*.97; H=f.LR*abs(f.u[1])+2.4; s.H=H; tp=f.taper
        prof=lambda y: np.maximum(s.tm+2*tp*(H/2-y),1.5); s.prof=(prof(0.),s.tm,prof(H)); s.zt,s.yt,Ct=plate(prof,H,2*HW); s.zw,s.yw,Cw=plate(prof,H,110.,nz=44); s.Ct,s.Cw=Ct*flex,Cw*flex; s.ins=f.a<f.r-5 and f.a<f.r*1. and (f.r-f.a)>0; s.root=f.r+(H/2 if s.ins else -H/2); s.gA=(f.D/2/nx+s.tm/2)/f.r
        ql=2000.**2*np.pi*f.D/2/E2; s.Q0=ql*f.L; s.dl=7.68e-5*s.Q0**.9/f.L**.8; s.ks=s.Q0/s.dl**(10/9)/nv; s.HW=HW
    def tooth(s,th,rn): f=s.f; return np.array(slices(f.P,f.t,f.u,f.n,f.a,f.cg,f.sg,f.i,f.lo,f.hi,f.S,f.w,f.h,f.L,f.step,f.Rmax,th,rn,s.nv,.12)).reshape(-1,6)
    def phase(s,x,rng):
        f=s.f; tp=2*np.pi/f.z2; R=[]
        for k in range(-12,13):
            tc=x+k*tp
            for sd in(1,-1):
                th=tc-s.gA if sd>0 else -tc-s.gA
                if th<f.lo or th>f.hi: continue
                a=s.tooth(th,rng.random())
                if len(a)==0: continue
                a=a[np.abs(a[:,3])<s.HW]; z=a[:,3]*sd; R.append(np.c_[a[:,0]+1000*(k+20)+(500 if sd<0 else 0),np.full(len(a),k),np.full(len(a),k if sd>0 else k+1),np.full(len(a),sd),z,(s.root-a[:,2] if s.ins else a[:,2]-s.root),a[:,4],a[:,5]])
        R=np.concatenate(R); s.R=R; n=len(R); C=np.zeros((n,n)); W=weights(s.zt,s.yt,R[:,4],R[:,5]); A=W@s.Ct@W.T; W=weights(s.zw,s.yw,R[:,4],s.H-R[:,5]); B=W@s.Cw@W.T; ss=R[:,3][:,None]*R[:,3][None]
        s.C=ss*(A*(R[:,1][:,None]==R[:,1][None])+B*(R[:,2][:,None]==R[:,2][None])); return s
    def solve(s,phi,d0,q=None):
        R=s.R; d=R[:,3]*phi*R[:,7]-R[:,6]+d0; q=np.zeros(len(d)) if q is None else q
        for it in range(60):
            p=np.clip(d-s.C@q,0,None); F=q-s.ks*p**(10/9)
            if np.abs(F).max()<.02: break
            act=(p>0)|(q>0); i=np.where(act)[0]; J=np.eye(len(i))+(s.ks*10/9*p[i]**(1/9))[:,None]*s.C[np.ix_(i,i)]; dq=np.zeros(len(d)); dq[i]=np.linalg.solve(J,-F[i]); q=q+dq*(1. if it<25 else .5)
        q=np.clip(q,0,None); return q,(q*R[:,3]*R[:,7]).sum()/1e3
    def rollers(s,q):
        ids=np.unique(s.R[:,0]); t=np.array([q[s.R[:,0]==k].sum() for k in ids]); sd=np.array([s.R[s.R[:,0]==k,3][0] for k in ids]); return t,sd
def study(q,d0=.008,nph=16,T1=1000.,rows=1,inside=False,flex=True):
    s=El(q,flex=flex); rng=np.random.default_rng(1); tp=2*np.pi/s.f.z2; out=[]; lim=s.Q0/s.nv
    for x in (np.arange(nph)+.5)/nph*tp:
        s.phase(x,rng); q0,_=s.solve(0.,d0); r0=s.rollers(q0)[0]
        # torque vs rotation
        ph=[0.];Ts=[0.];pk=[q0.max()/lim]; qq=q0; res={}
        dphi=2e-5; k=0
        while pk[-1]<1 and k<200:
            k+=1; f_=ph[-1]+dphi; qq,T=s.solve(f_,d0,qq); ph.append(f_);Ts.append(T);pk.append(qq.max()/lim)
            if 'T1' not in res and T>=T1:
                t,sd=s.rollers(qq); res['T1']=((t[sd>0]>.05*s.Q0).sum(),f_)
        t,sd=s.rollers(qq); n2=(t[sd>0]>.05*s.Q0).sum(); T2=np.interp(1,pk,Ts); out.append((T2,n2*rows,res.get('T1',(np.nan,np.nan))[0]*rows,T1/np.interp(T1,Ts,ph)*4.848e-6 if Ts[-1]>T1 else np.nan,(r0>.01*s.Q0).sum()*rows,q0.sum()))
    o=np.array(out); return s,o
if __name__=="__main__":
    import time; L=lambda fn,k: store.load(fn)[k]
    q=L('tp.pkl',4)[1]
    for fl,d0 in((False,0.),(True,0.),(True,.006),(True,.012)):
        t=time.time(); s,o=study(q,d0,nph=8,flex=fl); print('F36 flex',fl,'d0',d0,'prof',np.round(s.prof,1),'T2000 %.0f/%.0f n %.1f | at 1000 N m: n %.1f K %.0f | at rest n %.1f sumN %.0f'%(o[:,0].mean(),np.percentile(o[:,0],5),o[:,1].mean(),np.nanmean(o[:,2]),np.nanmean(o[:,3]),o[:,4].mean(),o[:,5].mean()),round(time.time()-t,1),flush=True)
