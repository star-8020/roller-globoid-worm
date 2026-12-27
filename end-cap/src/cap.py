"""Worm end and end cap as solids. + end built, start 2 = half turn about x, - end = half turn about y.
Both parts are cut only by tools that are open along x: the worm from outside, the cap from the worm side."""
import sys; sys.path.insert(0,'./work/s320')
from turn import *
from solids import *
from worm import AX, HALF, tube, surf_face, FLOOR
from race import raceT, raceU, GAM
import worm as W0, time, os
OUT='./work/out/'; os.makedirs(OUT,exist_ok=True)
H=2+GAP; HL=5.9+.15; XCB=50.; XEAR=XL+8.; RC=49.5; XT=XL+2+GAP-RT; SEAM,ISL=96.5,158.; RISL=43.5; SHAFT=25.4; XBRG=94.; RSL=29.5; RCH=.1
FLIP=turn(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,1,0)),np.pi)
def pol(x,r,f): return np.stack([x+0*f,-r*np.cos(f),-r*np.sin(f)],-1)
def loadturn(nm): T=Turn(nm); T.v=np.load(f'./work/v_{nm}.npy'); return T
def frames(nm,n1=90,n2=60):
    T=loadturn(nm); C,u,f,r,n=T.curve(T.v,n1,n2); t=np.gradient(C,np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))],axis=0); t[-1]=[-1,0,0]
    m=np.cross(u,t); m/=np.linalg.norm(m,axis=1)[:,None]; m*=np.sign(m[0,0]); er,_=base(f); return C,u,t,m,f,er
def reach(C,u,B):
    """for every station: how far the shadow (seen along x) of any roller of the row reaches along its own ruling, from the point B"""
    p=lambda v:v[:,1:]; up=p(u); U=np.linalg.norm(up,axis=1); e=up/U[:,None]; w=np.stack([-e[:,1],e[:,0]],-1); halfL=5.9*U+2*np.sqrt(1-U**2)   # roller shadow: 4 wide, 2*halfL long
    q=np.arange(4.5,10.,.02); out=[]
    for sg in (-1,1):
        P=p(B)[:,None]+sg*q[None,:,None]*e[:,None]; cov=np.zeros(P.shape[:2],bool)
        for c,ek,wk,h in zip(p(C),e,w,halfL): d=P-c; cov|=(np.abs(d@ek)<=h)&(np.abs(d@wk)<=2.)
        out.append(np.where(cov.any(1),q[(cov*np.arange(len(q))).argmax(1)],0.)/U)
    return out
def edges(C,u,m,er,side,h=H,play=.15):
    """long edges of the guide surface on side +1 (cap) or -1 (worm): walls along x clear the whole swept roller by `play`"""
    from scipy.ndimage import maximum_filter1d,gaussian_filter1d
    B=C+side*h*m; f=lambda v:gaussian_filter1d(maximum_filter1d(v,5,mode='nearest'),1.5,mode='nearest')+play; lo,hi=(f(v) for v in reach(C,u,B)); return B-lo[:,None]*u,B+hi[:,None]*u
def tool(nm,side,xfar,i0=0,n1=90,n2=60,play=.15):
    C,u,t,m,f,er=frames(nm,n1,n2); a,b=edges(C,u,m,er,side,play=play); a,b=a[i0:],b[i0:]; k=lambda P: np.stack([np.full(len(P),xfar),P[:,1],P[:,2]],-1); g=lambda P,Q,n: P[:,None]*(1-np.linspace(0,1,n)[None,:,None])+Q[:,None]*np.linspace(0,1,n)[None,:,None]
    A_,B_=k(a),k(b); F=[surf_face(g(p,q,2)) for p,q in ((a,b),(b,B_),(B_,A_),(A_,a))]
    for e in (0,-1): F.append(surf_face(g(np.stack([a[e],b[e]]),np.stack([A_[e],B_[e]]),2)))
    s=sew(F,2e-3); return s
def slotbox(phs,c0,c1,h0,h1,x0,x1):
    """box in the frame of a slot: c along +phi, h radial from RS"""
    er,ef=base(np.array([phs])); er,ef=er[0],ef[0]; P=[RS*er+c*ef+h*er for c,h in ((c0,h0),(c1,h0),(c1,h1),(c0,h1))]; w=BRepBuilderAPI_MakePolygon(); [w.Add(gp_Pnt(x0,float(p[1]),float(p[2]))) for p in P]; w.Close()
    return TopoDS.Solid_s(BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(),gp_Vec(x1-x0,0,0)).Shape())
def sector(f0,f1,r0,r1_,x0,x1):                                              # degrees
    f=np.radians(f0); p=lambda r:gp_Pnt(x0,-r*np.cos(f),-r*np.sin(f)); w=BRepBuilderAPI_MakePolygon(); [w.Add(q) for q in (p(r0),p(r1_))]
    q=lambda r,x:gp_Pnt(x,-r*np.cos(f),-r*np.sin(f)); w=BRepBuilderAPI_MakePolygon(); [w.Add(v) for v in (q(r0,x0),q(r1_,x0),q(r1_,x1),q(r0,x1))]; w.Close()
    return TopoDS.Solid_s(shapes(BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(w.Wire()).Face(),AX,float(np.radians(f1-f0))).Shape(),TopAbs_SOLID)[0])
def ring(x0,x1,r0,r1_): return revolve([(x0,r0,0),(x1,r0,0),(x1,r1_,0),(x0,r1_,0)],AX)
def cyl_x(x0,x1,rad,f,rr): 
    f=np.radians(f); return TopoDS.Solid_s(BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x0,-rr*np.cos(f),-rr*np.sin(f)),gp_Dir(1,0,0)),rad,x1-x0).Shape())
def tooth_tool(clear=.5):
    """space swept by the wheel teeth, with clearance: walls of the groove moved in by roller diameter - clear"""
    e=-(4-clear); qa=np.radians(np.arange(-26.4,26.4+2*np.degrees(GAM),.4)); Y=np.linspace(-8.1,9.3,9); Q,YY=np.meshgrid(qa,Y,indexing='ij'); A=raceT(Q,YY,e,False); B=raceU(-Q+2*GAM,YY,e,False)
    def fill(P0,P1,n=5):
        w=np.linspace(0,1,n)[None,:]; r0,r1_=(np.hypot(P[...,1],P[...,2]) for P in (P0,P1)); f0,f1=(np.arctan2(P[...,2],P[...,1]) for P in (P0,P1)); f1=f0+(f1-f0+np.pi)%(2*np.pi)-np.pi
        r=r0[:,None]*(1-w)+r1_[:,None]*w; f=f0[:,None]*(1-w)+f1[:,None]*w; return np.stack([P0[:,None,0]*(1-w)+P1[:,None,0]*w,r*np.cos(f),r*np.sin(f)],-1)
    g=tube([A,fill(A[:,-1],B[:,-1]),B[:,::-1],fill(B[:,0],A[:,0])],cuts=list(range(14,136,14))); core=W0.arcbody(156.6,90.); return max(solids(boole(BRepAlgoAPI_Cut,g,core)),key=props)
SCREW=(117.,34.)
def both(L): return L+[moved(s,HALF) for s in L]
XS=46.; RIM=86.5; XPL=50.; SHOLE=(117.,34.)
def s0(nm): T=loadturn(nm); return int(round(((np.degrees(T.f0)-SEAM) if nm=='A' else 7.1)/T.D*89))
def build_worm(log=print):
    """old body (92 long) + four open pockets per end + four straight slots. Every tool is open towards the end face"""
    w=load('./work/worm0.brep'); tools=[]
    for nm in 'AB':
        ph=np.radians(PHS if nm=='A' else -PHS)
        tools+=[tool(nm,-1,62.,s0(nm)),slotbox(ph,-2.1,2.1,-HL-.05,HL+.05,-62. if nm=='A' else 0.,62.),slotbox(ph,-5.05,2.1,-HL-.05,HL+1.6,XT-.1,62.)]
    tools+=[sector(RIM,SEAM,57.,80.,38.5,62.)]                       # the rim outside the pocket would be a loose 1.5 mm sliver: the cap carries it instead
    allt=both(tools)+both([cyl_x(XS-14,XS+1,2.1,*SHOLE)]); allt=allt+[moved(s,FLIP) for s in allt]
    r=boole(BRepAlgoAPI_Cut,w,allt); S=solids(r); log('worm solids',[(valid(s),round(props(s)/1e3,3)) for s in S]); return max(S,key=props)
def nose(nm,play=.03):
    ph=np.radians(PHS if nm=='A' else -PHS); m0=boole(BRepAlgoAPI_Common,tool(nm,1,XS+2.,s0(nm)+(1 if nm=='A' else 0),play=.4),boole(BRepAlgoAPI_Fuse,tool(nm,-1,62.,s0(nm),play=play),[slotbox(ph,-2.6,1.98,-HL,HL+1.5,XT,62.),slotbox(ph,-2.6,2.1,-5.8,5.8,XT,62.)])); n=[max(solids(m0),key=props),slotbox(ph,-4.95,-2.1,-HL,HL+1.5,XT,XS+2.)]
    r=boole(BRepAlgoAPI_Fuse,n[0],n[1]); r=max(solids(r),key=props)
    assert abs(props(r)-sum(props(x) for x in solids(boole(BRepAlgoAPI_Fuse,n[0],n[1]))))<.01, 'loose piece'
    return boole(BRepAlgoAPI_Cut,r,[slotbox(ph,-2.3,0.,-HL-.3,HL+1.7,XT-1.,XT+.4)])        # lead-in at the tip
def build_cap(log=print):
    body=revolve([(XS,SHAFT+.02,0),(XBRG,SHAFT+.02,0),(XBRG,RSL,0),(XPL+1.,RSL,0),(XPL+1.,RC,0),(XS,RC,0)],AX)
    tt=tooth_tool(); tt=[tt,moved(tt,HALF)]; lim=W0.arcbody(142.9,70.); ear=boole(BRepAlgoAPI_Common,sector(66.,SEAM+14.,40.,75.,XS,XPL),lim); ear=max(solids(boole(BRepAlgoAPI_Cut,ear,tt)),key=props)
    A=nose('A'); A=max(solids(boole(BRepAlgoAPI_Cut,A,tt)),key=props); B=nose('B'); B=max(solids(boole(BRepAlgoAPI_Common,B,ring(20.,60.,1.,RC))),key=props); log('parts',[valid(x) for x in (ear,A,B)])
    rim=boole(BRepAlgoAPI_Common,sector(RIM+.15,SEAM-.1,57.2,80.,38.8,XS+1.),lim); rim=boole(BRepAlgoAPI_Cut,rim,tt+[tool('A',-1,XS+3.,0,play=.15),tool('A',1,XS-15.,0,play=.15)]); rim=max(solids(rim),key=props); log('rim',valid(rim),props(rim))
    b=boole(BRepAlgoAPI_Fuse,body,both([ear,A,B,rim])); S=solids(b); log('cap blank',len(S),valid(S[0]))
    r=boole(BRepAlgoAPI_Cut,S,both([cyl_x(XS-1,XPL+2,2.75,*SHOLE)])); S=solids(r); log('cap solids',[(valid(s),round(props(s)/1e3,3)) for s in S]); return max(S,key=props)
if __name__=="__main__":
    t0=time.time()
    if 'w' in sys.argv[1]: s=build_worm(); save(s,OUT+'worm.brep'); print('worm',round(time.time()-t0))
    from OCP.ShapeFix import ShapeFix_Shape
    def fix(s):
        if valid(s): return s
        f=ShapeFix_Shape(s); f.Perform(); t=solids(f.Shape())[0]; print('repaired',valid(t),abs(props(t)-props(s))<1); return t
    if 'c' in sys.argv[1]: s=fix(build_cap()); save(s,OUT+'cap.brep'); print('cap',round(time.time()-t0))
