"""3-D bricks: one wheel tooth clamped at its root, thickness from the CAD flanks; nominal root bending stress per tooth and phase."""
import store
import numpy as np,pickle,sys; import scipy.sparse as sp; from scipy.sparse.linalg import splu; from scipy.interpolate import RegularGridInterpolator as RI
E=206e3; nu=.3
def run(nm):
    zt,Rt,TH=pickle.load(open(store.OUT+f'/{nm}_thk.pkl','rb')); root,T,Tph,Mp,rr=pickle.load(open(store.OUT+f'/tf_{nm}.pkl','rb')); s=1 if nm!='H' else -1
    top=Rt[-1] if s>0 else Rt[0]; h=abs(top-root); nz,nh,nt=30,14,6; HW=dict(E=27.,ref=30.).get(nm,31.); z=np.linspace(-HW,HW,nz+1); y=np.linspace(0,h,nh+1); I=RI((zt,Rt),TH,bounds_error=False,fill_value=None); Z,Y=np.meshgrid(z,y,indexing='ij'); t=I(np.stack([Z,root+s*Y],-1)); xi=np.linspace(-.5,.5,nt+1)
    X=np.stack([xi[None,None]*t[...,None],np.broadcast_to(Y[...,None],t.shape+(nt+1,)),np.broadcast_to(Z[...,None],t.shape+(nt+1,))],-1); idx=np.arange(X[...,0].size).reshape(X.shape[:3]); P=X.reshape(-1,3)
    c=[idx[a:nz+a,b:nh+b,d:nt+d].ravel() for a,b,d in((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))]; el=np.stack(c,1); sg=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]); lam=E*nu/(1+nu)/(1-2*nu); mu=E/2/(1+nu); D=np.diag([lam+2*mu]*3+[mu]*3); D[:3,:3]+=lam*(1-np.eye(3)); K=np.zeros((len(el),24,24)); Kua=np.zeros((len(el),24,9)); Kaa=np.zeros((len(el),9,9)); g=1/np.sqrt(3)
    def B(dN):
        n=dN.shape[2]; b=np.zeros((len(el),6,3*n)); dx,dy,dz=dN[:,0],dN[:,1],dN[:,2]; b[:,0,0::3]=dx;b[:,1,1::3]=dy;b[:,2,2::3]=dz;b[:,3,0::3]=dy;b[:,3,1::3]=dx;b[:,4,1::3]=dz;b[:,4,2::3]=dy;b[:,5,0::3]=dz;b[:,5,2::3]=dx; return b
    def dn(p): return np.stack([sg[:,k]*np.prod([(1+sg[:,m]*p[m]) for m in range(3) if m!=k],0)/8 for k in range(3)])
    J0=np.einsum('kn,enj->ekj',dn((0,0,0)),P[el]); d0=np.linalg.det(J0)
    for p in np.array(np.meshgrid(*[[-g,g]]*3)).reshape(3,-1).T:
        J=np.einsum('kn,enj->ekj',dn(p),P[el]); de=np.linalg.det(J); b=B(np.linalg.solve(J,np.broadcast_to(dn(p),(len(el),3,8)))); q=np.diag(-2*p); bi=B(np.linalg.solve(J0,np.broadcast_to(q,(len(el),3,3))))*(d0/de)[:,None,None]; w=np.abs(de)[:,None,None]     # incompatible bending modes (Wilson-Taylor)
        K+=w*np.einsum('eki,kl,elj->eij',b,D,b); Kua+=w*np.einsum('eki,kl,elj->eij',b,D,bi); Kaa+=w*np.einsum('eki,kl,elj->eij',bi,D,bi)
    K-=np.einsum('eia,eab,ejb->eij',Kua,np.linalg.inv(Kaa),Kua); dof=(3*el[:,:,None]+np.arange(3)).reshape(len(el),-1); G=sp.csc_matrix((K.ravel(),(np.repeat(dof,24,1).ravel(),np.tile(dof,(1,24)).ravel())),shape=(P.size,P.size)); base=np.unique(idx[:,0].ravel()); fx=(3*base[:,None]+np.arange(3)).ravel(); fr=np.setdiff1d(np.arange(P.size),fx); lu=splu(G[fr][:,fr]); Gbf=G[fx][:,fr]; w=np.gradient(z); out=[]
    sgx=np.sign(np.mean([N[:,0].sum() for _,_,N in T]))
    for p,XX,N in T:
        F=np.zeros(P.size); ld=[]
        for q,n in zip(XX,N):
            a=np.clip((q[2]+HW)/2/HW*nz,0,nz-1e-6); b=np.clip(s*(q[1]-root)/h*nh,0,nh-1e-6); i,j=int(a),int(b); a-=i;b-=j
            for di,dj,wt in((0,0,(1-a)*(1-b)),(1,0,a*(1-b)),(0,1,(1-a)*b),(1,1,a*b)): F[3*idx[i+di,j+dj,0 if n[0]>0 else nt]+0]+=n[0]*wt; 
        u=lu.solve(F[fr]); R=(Gbf@u).reshape(-1,3); xb=P[base,0]; col=np.searchsorted(z,P[base,2]-1e-6); m=np.bincount(col,R[:,1]*xb,nz+1); sig=6*np.abs(m)/w/t[:,0]**2; U=np.zeros(P.size); U[fr]=u; d=max(abs(U[0::3])); out.append((p,sig.max(),d,np.abs(N[:,0].sum()),F@U))
    o=np.array(out); S=np.zeros(len(Tph)); Df=S.copy(); np.maximum.at(S,o[:,0].astype(int),o[:,1]); np.maximum.at(Df,o[:,0].astype(int),o[:,2])
    Fs=np.bincount(o[:,0].astype(int),o[:,3],len(Tph)); W_=np.bincount(o[:,0].astype(int),o[:,4],len(Tph)); dt=W_/Fs; Kt=Tph/(dt/rr)/206264.8; Kr=Tph/Mp/206264.8; Ka=1/(1/Kr+2/Kt)
    print(nm,'stiffness N m/arcsec: rollers only %.0f, teeth only %.0f, both with worm thread as stiff as the teeth %.0f'%(Kr.mean(),Kt.mean(),Ka.mean()))
    print(nm,'height %.1f root thickness %.1f..%.1f'%(h,t[:,0].min(),t[:,0].max()),'| torque mean %.0f | root stress worst tooth: mean %.0f, max %.0f MPa | tip bending mean %.3f max %.3f mm'%(Tph.mean(),S.mean(),S.max(),Df.mean(),Df.max()))
    for al in(300,400,500): Tl=Tph*np.minimum(1,al/S); print('   root stress held to %d: torque mean %.0f, p5 %.0f'%(al,Tl.mean(),np.percentile(Tl,5)))
if __name__=="__main__": [run(n) for n in sys.argv[1:]]
