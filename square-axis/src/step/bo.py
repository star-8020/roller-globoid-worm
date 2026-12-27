"""Solids of the new form (OCCT). Worm coordinates: x along the worm axis, y away from the wheel, z = x cross y. Wheel: own axis z."""
import pickle,time,sys; from optP import *; import final; final.P=P; from thread import *; from optP import *; from solids import *
import solids as sld; sld.sew.__defaults__=(6e-3,)
from conv import Form2; f=Form2(N,dt=.2 if N!='L' else .1) if N!='ref' else Form(**{**P,'dt':.2}); f.z=np.linspace(-HW-2,HW+2,65); f.table()
g=Geo(f,TIP,-HW-.5,HW+.5); print('gam deg',np.degrees(g.gam),'thickness tip/pitch/root',[round(float(g.thick(R,0.)),2) for R in(TP,f.r2,f.r2-6.5)])
b1=np.array([0,-1.,0]); b2=np.cross(f.e,b1); M=np.stack([f.e,[0,1.,0],-b2]); tp=2*np.pi/f.z2
AXW=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0)); AXY=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,1,0)); AXZ=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1))
sm=lambda x:(lambda x:x*x*x*(10-15*x+6*x*x))(np.clip(x,0,1))
def strip(q,y,off=0.):
    """axis line of the roller at strip q (worm frame, worm angle 0, tooth centred at wheel angle 0), and the push direction"""
    y=np.atleast_1d(y); pt=lambda q:(np.array([Ro.from_rotvec(-f.e*(f.i*(q-g.gam))).as_matrix()@(Wh(q)@(f.C+yy*f.u)-f.O) for yy in y]))@M.T
    P0=pt(q); U=(f.u@Wh(q).T); U=Ro.from_rotvec(-f.e*(f.i*(q-g.gam))).as_matrix()@U; U=M@U; N=np.cross(np.broadcast_to(U,P0.shape),pt(q+1e-4)-P0); N/=np.linalg.norm(N,axis=1,keepdims=True); N*=np.sign(N[:,:1]); return P0,U,N
def spline_rev(pts,ax,closed_pts):
    """revolve a profile: smooth curve through pts (n,3) closed by straight lines over closed_pts"""
    from OCP.GeomAPI import GeomAPI_PointsToBSpline
    A=TColgp_Array1OfPnt(1,len(pts)); [A.SetValue(k+1,gp_Pnt(*map(float,p))) for k,p in enumerate(pts)]; c=GeomAPI_PointsToBSpline(A,3,8,GeomAbs_C2,1e-4).Curve(); W=BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(c).Edge()); q=[pts[-1]]+list(closed_pts)+[pts[0]]
    for a_,b_ in zip(q[:-1],q[1:]): W.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float,a_)),gp_Pnt(*map(float,b_))).Edge())
    return TopoDS.Solid_s(shapes(BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(W.Wire()).Face(),ax).Shape(),TopAbs_SOLID)[0])
from OCP.GeomAbs import GeomAbs_C2
# ---- wheel tip and root, worm tip and floor profiles
Rtip=lambda z: np.minimum(160.,TP+AR-np.sqrt(AR**2-z**2))
zz=np.linspace(-HW,HW,121); phi=np.radians(np.linspace(-65,65,521)); PH,ZZ=np.meshgrid(phi,zz,indexing='ij'); X=np.stack([Rtip(ZZ)*np.sin(PH),Rtip(ZZ)*np.cos(PH)-f.a,ZZ],-1)@M.T
rr=np.hypot(X[...,1],X[...,2]).ravel(); xx=X[...,0].ravel(); XF=np.linspace(-XB1-4,XB1+4,113); fl=np.array([rr[np.abs(xx-x)<1.2].min() if (np.abs(xx-x)<1.2).any() else np.nan for x in XF]); fl=np.fmin(fl,fl[::-1])-.8
qs=np.radians(np.linspace(max(QA+3,0.),QB-1.5,60)); E1=np.array([strip(q,-LH-.15)[0][0] for q in qs]); tipx,tipr=E1[:,0],np.hypot(E1[:,1],E1[:,2]); E2=np.array([strip(q,LH+.2)[0][0] for q in qs]); f2x,f2r=E2[:,0],np.hypot(E2[:,1],E2[:,2])
floor=lambda x: np.minimum(np.interp(np.abs(x),XF,fl),np.interp(np.abs(x),f2x,f2r,left=1e3,right=1e3)); tiprad=lambda x: np.interp(np.abs(x),tipx,tipr)

al=np.radians(np.linspace(-80,80,321)); xw=np.linspace(XB0,XB1,115); A_,X_=np.meshgrid(al,xw,indexing='ij'); rt=tiprad(X_); V=np.stack([X_,-rt*np.cos(A_),rt*np.sin(A_)],-1)@M+f.O; RW=np.hypot(V[...,0],V[...,1]).ravel(); ZW=np.abs(V[...,2]).ravel()
zr=np.linspace(0,HW+3,34); Rroot=np.array([RW[np.abs(ZW-z)<.6].min() for z in zr])-1.6; print('root radius by z',Rroot[::6].round(1),'floor radius x=0,50,60,80,100',floor(np.array([0,XB0,XB1])).round(1),'tip',tiprad(np.array([XB0,XB1])).round(1))
pR=np.polynomial.Polynomial.fit(zr[:31]**2,Rroot[:31],3); Rr=lambda z: pR(np.asarray(z)**2)-max(0,(pR(zr[:31]**2)-Rroot[:31]).max())
def yz(z,R): return np.stack([0*z,R,z],-1)
def wheel():
    sld.UNI=True
    t0=time.time(); z=np.linspace(-HW-1.5,HW+1.5,64); core_z=np.linspace(-HW-3,HW+3,41); core=spline_rev(yz(core_z,Rr(core_z)),AXZ,[(0,80,HW+3),(0,80,-HW-3)])
    v=np.linspace(-9.5-LH+5.9,O.get("VT",14.),10); Z,Vv=np.meshgrid(np.linspace(-HW-1,HW+1,NZ),v,indexing='ij'); Rg=f.r2+Vv
    T,R,Zz=g.A(Z,Rg); xyz=lambda T,R,Z,a: np.stack([R*np.sin(a)+T*np.cos(a),R*np.cos(a)-T*np.sin(a),Z],-1)
    Af=xyz(T,R,Zz,tp); T,R,Zz=g.B(Z,Rg); Bf=xyz(T,R,Zz,0.)          # space between tooth 0 (its B side) and tooth 1 (its A side)
    def fill(a_,b_,n=5): w=np.linspace(0,1,n)[None,:,None]; ra,rb=np.hypot(a_[...,0],a_[...,1]),np.hypot(b_[...,0],b_[...,1]); fa,fb=np.arctan2(a_[...,0],a_[...,1]),np.arctan2(b_[...,0],b_[...,1]); w=w[...,0]; r=ra[:,None]*(1-w)+rb[:,None]*w; p=fa[:,None]*(1-w)+fb[:,None]*w; return np.stack([r*np.sin(p),r*np.cos(p),a_[:,None,2]*(1-w)+b_[:,None,2]*w],-1)
    tool=tube([Bf,fill(Bf[:,-1],Af[:,-1]),Af[:,::-1],fill(Af[:,0],Bf[:,0])]); s=max(solids(boole(BRepAlgoAPI_Cut,tool,core)),key=props); print('gap tool',valid(tool),valid(s),round(time.time()-t0,1))
    zt=np.linspace(-26,26,41); zt=np.linspace(-1,1,41)*(np.sqrt(AR**2-(AR-160+TP)**2)-.01); Zc=zt[-1]; blank=spline_rev(yz(zt,Rtip(zt)),AXZ,[(0,160,HW),(0,128,HW),(0,118,HW),(0,118,-HW),(0,128,-HW),(0,160,-HW)])
    W=boole(BRepAlgoAPI_Cut,blank,[moved(s,turn(AXZ,-tp*k)) for k in range(-KT,KT)]); sec=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0,0,-50),gp_Dir(0,0,1),gp_Dir(float(np.sin(KT*tp)),float(np.cos(KT*tp)),0)),200.,100.,float(2*KT*tp)).Shape(); W=boole(BRepAlgoAPI_Common,W,sec); S=solids(W); print('wheel',len(S),[valid(x) for x in S],'cm3',[round(props(x)/1e3,1) for x in S],round(time.time()-t0,1)); return max(S,key=props)
def groove():
    y=np.r_[-27.,-19.,-13.,-9.,-6.,-3.,0.,3.,6.,8.,O.get("YB",10.)]*(LH+4.1)/10.; qd=np.r_[np.arange(QA,LO-1.1,.4),np.arange(LO-1,LO+1,.12),np.arange(LO+1.2,HI-1,.4),np.arange(HI-.9,HI+1,.12),np.arange(HI+1.2,QB,.4)]; q=np.radians(qd); A,cyl=[],[]
    for a_ in q:
        p,U,N=strip(a_,y); dq=max(np.radians(P['lo'])-a_,a_-np.radians(P['hi']),0); off=f.D/2+.15*sm(np.degrees(dq)/.5)+.35*sm(np.degrees(dq)/4)+RIN*sm((LO-np.degrees(a_))/3.); A.append(p-N*off)
    A=np.array(A); psi=np.arctan2(-A[...,2],-A[...,1]); rho=np.hypot(A[...,1],A[...,2])
    # outer wall: clears the same tooth's B flank running and while the worm is lowered in
    k=np.arange(3,len(q)-3,5); k=k[(qd[k]>QA+.5)&(qd[k]<QB-1)]; m=np.arange(0,10); G=[]
    for a_ in k:
        t=q[a_]; ps,rh=psi[a_][m],rho[a_][m]; run=back2(ps,rh,t+np.radians(np.arange(-WT,WT+.01,.3))); lf=np.max([back2(ps,rh,t+np.radians(np.arange(-WT,WT+.01,.6)),l) for l in(2,4,6,8,10,12,14,17,20)],0); G.append(np.maximum(run,lf)-A[a_][m][:,0])
    G=np.array(G); need=np.array([(np.where((g_>0)&(g_<60),g_,-1e3)+A[a_][m][:,0]).max() for g_,a_ in zip(G,k)])     # largest x of the tooth in this meridian: the back of the thread stands square to the worm axis
    from scipy.optimize import linprog
    u=(qd-(QA+QB)/2)/((QB-QA)/2); Bq=lambda u: np.stack([u**r for r in range(7)],-1); BB=Bq(u[k]); lp=linprog(BB.sum(0),A_ub=-BB,b_ub=-(need+O.get("BM",1.1)),bounds=(None,None)); xw=Bq(u)@lp.x; print('wall',lp.status,'spare mean %.2f max %.2f'%((BB@lp.x-need).mean(),(BB@lp.x-need).max()))
    q2,y2=np.meshgrid((qd-32)/16,y/10,indexing='ij'); B=A.copy(); B[...,0]=xw[:,None]
    fi=lambda a_,b_:a_[:,None]+np.linspace(0,1,5)[None,:,None]*(b_-a_)[:,None]
    walls=[A,fi(A[:,-1],B[:,-1]),B[:,::-1],fi(B[:,0],A[:,0])]; allw=[w_[:,j_] for w_ in walls for j_ in (0,-1)]
    def key(G_,k,nu): return min(np.abs(G_[0,0]-w_[k]).max()+np.abs(G_[-1,0]-w_[k+nu-1]).max() for w_ in allw)
    sld.PUQ=qd; sld.KEY=key; T=tube(walls,cuts=[int(np.argmin(np.abs(qd-v_))) for v_ in CUTS]); sld.PUQ=None; return T,A
    n=len(q); return tube([A,fi(A[:,-1],B[:,-1]),B[:,::-1],fi(B[:,0],A[:,0])],cuts=[int(np.argmin(np.abs(qd-v_))) for v_ in CUTS]),A
def back2(psi,rho,th,lift=0.):
    Z,R=np.meshgrid(np.linspace(-HW,HW,25),np.linspace(f.r2-7.-LH+5.9,160.,12),indexing='ij'); T,Rr_,Zz=g.B(Z,R); X0=np.stack([T,Rr_,Zz],-1).reshape(-1,3); best=np.full(psi.shape,-1e9)
    for t in np.atleast_1d(th):
        W=(X0@Wh(t).T-f.O-np.array([0,lift,0]))@M.T; al=np.arctan2(-W[:,2],-W[:,1]); rw=np.hypot(W[:,1],W[:,2]); a_=(psi+f.i*(t)+np.pi)%(2*np.pi)-np.pi; I=CT(np.c_[al*60,rw],W[:,0],fill_value=np.nan)(a_*60,rho); best=np.fmax(best,np.where(np.isnan(I),-1e9,I))
    return best
def worm():
    t0=time.time(); G,A=groove(); print('groove tool',valid(G),round(time.time()-t0,1)); xf=np.linspace(max(XB0-14,2),XB1+13,41); fr=lambda x: np.where(x<=XB1-.5,floor(x),floor(np.array(XB1-.5))+(x-XB1+.5)*.9)
    core=spline_rev(np.stack([xf,fr(xf),0*xf],-1),AXW,[(XB1+13,0,0),(xf[0],0,0)]); G=max(solids(boole(BRepAlgoAPI_Cut,G,core)),key=props); print('trimmed',valid(G),round(time.time()-t0,1))
    xb=np.linspace(XB0,XB1,31); h1=spline_rev(np.stack([xb,tiprad(xb),0*xb],-1),AXW,[(XB1,0,0),(XB0,0,0)]); T=[G,moved(G,turn(AXW,np.pi))]; half=boole(BRepAlgoAPI_Cut,h1,T); bx=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(XB1-EC,0,0),gp_Dir(1,0,0)),150.,10.).Shape(); tr_=lambda s_:(lambda t:(t.SetTranslation(gp_Vec(s_,0,0)),t)[1])(gp_Trsf()); T2=[boole(BRepAlgoAPI_Common,moved(x_,tr_(s_)),bx) for x_ in T for s_ in((2.5,) if EC<4 else (2.2,4.4))]; half=boole(BRepAlgoAPI_Cut,half,T2); S=solids(half); print('half',len(S),[round(props(s)/1e3,2) for s in S],round(time.time()-t0,1)); half=max(S,key=props)
    w0=float(floor(np.array(0.))); xm=np.linspace(-XB0-1,XB0+1,41); mid=spline_rev(np.stack([xm,floor(xm)-.3,0*xm],-1),AXW,[(XB0+1,0,0),(-XB0-1,0,0)])
    sh=[revolve([(XB1-1,0,0),(XB1-1,SH,0),(XB1+l,SH,0),(XB1+l,0,0)],AXW) for l in(60.,)]; left=moved(half,turn(AXY,np.pi)); shl=moved(sh[0],turn(AXY,np.pi))
    W=boole(BRepAlgoAPI_Fuse,[half],[mid,left,sh[0],shl]); S=solids(W); print('worm',len(S),[valid(s) for s in S],'cm3',[round(props(s)/1e3,1) for s in S],round(time.time()-t0,1)); return max(S,key=props)
if __name__=="__main__":
    pickle.dump(dict(gam=float(g.gam)),open(OD+'g.pkl','wb'))
    if sys.argv[1]=='wheel': save(wheel(),OD+'wheel.brep')
    else: save(worm(),OD+'worm.brep')
