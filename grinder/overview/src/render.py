"""Pictures of the machine with VTK. scene(mode, pose ...) -> image (PIL) and a function world -> pixel"""
from machine import *
import vtk, warnings
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
from PIL import Image
vtk.vtkObject.GlobalWarningDisplayOff()
BLUE,ORANGE,GREEN,TABLE,BASE,DARK,GOLD=(.27,.52,.86),(1.,.45,.08),(.20,.66,.42),(.80,.84,.90),(.90,.90,.89),(.42,.45,.50),(1.,.78,.25)
def colour(k):
    if k in("worm","wheel"): return BLUE
    if k.endswith("_pin"): return ORANGE
    if k[:2] in("SW","SR"): return DARK
    if k.startswith(("G1","G2","11_","04","I2")): return GREEN
    if k.startswith(("R1","H1","H2","I1","C3")): return (.68,.63,.78)
    if k.startswith(("08","07","06","03","05","T1","T2")): return TABLE
    if "balls" in k: return (.97,.97,.97)
    if k.startswith("W2"): return (.55,.40,.36)
    return BASE
def pd(V,F,sharp=35):
    P=vtk.vtkPolyData(); p=vtk.vtkPoints(); p.SetData(numpy_to_vtk(np.asarray(V,np.float64),deep=1)); c=vtk.vtkCellArray(); a=np.c_[np.full(len(F),3),F].astype(np.int64).ravel(); c.SetCells(len(F),numpy_to_vtkIdTypeArray(a,deep=1)); P.SetPoints(p); P.SetPolys(c)
    cl=vtk.vtkCleanPolyData(); cl.SetInputData(P); cl.SetTolerance(1e-6); n=vtk.vtkPolyDataNormals(); n.SetInputConnection(cl.GetOutputPort()); n.SetFeatureAngle(sharp); n.SplittingOn(); n.ConsistencyOn(); n.Update(); return n.GetOutput()
def mat(m): x=vtk.vtkMatrix4x4(); [x.SetElement(i,j,float(m[i,j])) for i in range(4) for j in range(4)]; return x
def raceway(x0=-15.,x1=15.,half=5.9,n=140):
    """the ground side of the worm groove as a thin strip just above it, worm frame at rest; q in deg"""
    d=np.loadtxt(os.path.join(ROOT,"step-320","points","worm_raceway_points_pure-motion.csv"),delimiter=",",skiprows=1); q=np.unique(d[:,0]); G=d[:,1:].reshape(len(q),-1,3)+[0,200,0]; N=np.cross(np.gradient(G,axis=0),np.gradient(G,axis=1)); N/=np.linalg.norm(N,axis=2,keepdims=True); N*=np.sign(-N[...,:1]); G=G+.15*N; k=(q>=x0-1e-6)&(q<=x1+1e-6); return grid(G[k])
def flank(ztop=99.,zbot=-99.):
    d=np.loadtxt(os.path.join(ROOT,"step-320","points","tooth_flank_points_pure-motion.csv"),delimiter=",",skiprows=1); m=len(np.unique(np.round(d[:,2],2))); G=d[:,:3]; r,t,z=G.T; X=np.stack([t,r,z],1)+.06*np.stack([d[:,4],d[:,3],d[:,5]],1); z0=np.where(np.abs(np.diff(r))>3)[0]; per=z0[0]+1; X=X.reshape(-1,per,3); Z=X[:,0,2]; X=X[(Z<=ztop)&(Z>=zbot)]; return grid(X) if len(X)>1 else (np.zeros((3,3)),np.array([[0,1,2]]))
def grid(G,off=0.):
    a,b=G.shape[:2]; i=np.arange(a*b).reshape(a,b); F=np.concatenate([np.stack([i[:-1,:-1],i[1:,:-1],i[1:,1:]],-1).reshape(-1,3),np.stack([i[:-1,:-1],i[1:,1:],i[:-1,1:]],-1).reshape(-1,3)]); return G.reshape(-1,3),F
class Scene:
    def __init__(s,mode,size=(1800,1240),hide=(),ss=2,edges=True):
        s.mode,s.size,s.ss=mode,size,ss; s.M,s.holes,s.Pw,s.u=load(); s.r=vtk.vtkRenderer(); s.r.SetBackground(1,1,1); s.w=vtk.vtkRenderWindow(); s.w.SetOffScreenRendering(1); s.w.SetSize(size[0]*ss,size[1]*ss); s.w.SetMultiSamples(0); s.w.AddRenderer(s.r); s.A={}
        skip={"worm":("SR","R1","wheel","T1","T2"),"wheel":("SW","H1","H2","worm")}[mode]+tuple(hide)
        for k,(g,v,f) in s.M.items():
            if k.startswith(skip): continue
            s.put(k,"spin" if k.startswith("SR") else g,v,f,colour(k),edges and "balls" not in k)
        for e,az,i in((42,-30,.52),(15,55,.36),(-20,-60,.22),(75,20,.26)):
            L=vtk.vtkLight(); L.SetLightTypeToCameraLight(); L.SetPosition(np.cos(np.radians(e))*np.sin(np.radians(az)),np.sin(np.radians(e)),np.cos(np.radians(e))*np.cos(np.radians(az))); L.SetFocalPoint(0,0,0); L.SetIntensity(i*1.15); s.r.AddLight(L)
        s.dyn=[]
    def put(s,k,g,V,F,c,edges=True,op=1.,sharp=35,flat=False):
        P=pd(V,F,sharp); m=vtk.vtkPolyDataMapper(); m.SetInputData(P); m.ScalarVisibilityOff(); a=vtk.vtkActor(); a.SetMapper(m); q=a.GetProperty(); q.SetColor(*c); q.SetAmbient(.75 if flat else .34); q.SetDiffuse(.35 if flat else .78); q.SetSpecular(.12); q.SetSpecularPower(25); q.SetOpacity(op); s.r.AddActor(a); L=[a]
        if edges:
            e=vtk.vtkFeatureEdges(); e.SetInputData(pd(V,F,180)); e.BoundaryEdgesOff(); e.NonManifoldEdgesOff(); e.ManifoldEdgesOff(); e.FeatureEdgesOn(); e.SetFeatureAngle(32); e.Update(); m=vtk.vtkPolyDataMapper(); m.SetInputData(e.GetOutput()); m.ScalarVisibilityOff(); m.SetResolveCoincidentTopologyToPolygonOffset(); b=vtk.vtkActor(); b.SetMapper(m); b.GetProperty().SetColor(*(np.array(c)*.45)); b.GetProperty().SetLineWidth(1.1*s.ss); b.GetProperty().LightingOff(); s.r.AddActor(b); L.append(b)
        s.A[k]=(g,L); return L
    def pose(s,p):
        s.p=p
        for k,(g,L) in s.A.items():
            for a in L: a.SetUserMatrix(mat(p.get(g,np.eye(4))))
    def drop(s,k):
        if k in s.A: [s.r.RemoveActor(a) for a in s.A.pop(k)[1]]
    def show(s,k,on):
        for a in s.A[k][1]: a.SetVisibility(on)
    def tube(s,k,pts,c=(.85,.1,.1),rad=3.,head=True,g="base",hl=None):
        """arrow along points"""
        pts=np.array(pts,float); hl=hl or rad*4.6; L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pts,axis=0),axis=1))]; cut=L[-1]-(hl*.9 if head else 0); t=np.linspace(0,cut,80); Q=np.stack([np.interp(t,L,pts[:,i]) for i in range(3)],1); end=pts[-1]; V,F=sweep(Q,rad); s.put(k,g,V,F,c,False,flat=True,sharp=80)
        if head: V,F=cone(Q[-1],end,rad*2.6); s.put(k+"h",g,V,F,c,False,flat=True,sharp=40)
    def cam(s,pos,foc,scale=None,up=(0,0,1),ang=22):
        c=s.r.GetActiveCamera(); c.SetPosition(*pos); c.SetFocalPoint(*foc); c.SetViewUp(*up)
        if scale: c.ParallelProjectionOn(); c.SetParallelScale(scale)
        else: c.SetViewAngle(ang)
    def shot(s):
        s.r.ResetCameraClippingRange(); s.w.Render(); f=vtk.vtkWindowToImageFilter(); f.SetInput(s.w); f.ReadFrontBufferOff(); f.Update(); o=f.GetOutput(); w,h,_=o.GetDimensions(); a=vtk_to_numpy(o.GetPointData().GetScalars()).reshape(h,w,-1)[::-1,:,:3]; return Image.fromarray(a.copy()).resize(s.size,Image.LANCZOS)
    def px(s,p,g=None):
        p=np.r_[np.asarray(p,float),1.]; p=(s.p[g]@p) if g else p; s.r.SetWorldPoint(*p); s.r.WorldToDisplay(); x,y,_=s.r.GetDisplayPoint(); return x/s.ss,s.size[1]-y/s.ss
def sweep(Q,r,n=20):
    T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1,keepdims=True); a=np.cross(T[0],[0,0,1.]); a=a if np.linalg.norm(a)>.1 else np.cross(T[0],[1.,0,0]); a/=np.linalg.norm(a); V=[]
    for q,t in zip(Q,T): a=a-t*(a@t); a/=np.linalg.norm(a); b=np.cross(t,a); w=np.linspace(0,2*np.pi,n,endpoint=False); V.append(q+r*(np.cos(w)[:,None]*a+np.sin(w)[:,None]*b))
    V=np.array(V); m=len(Q); F=[]
    for i in range(m-1):
        for j in range(n): k=(j+1)%n; F+=[[i*n+j,i*n+k,(i+1)*n+k],[i*n+j,(i+1)*n+k,(i+1)*n+j]]
    V=np.r_[V.reshape(-1,3),[Q[0],Q[-1]]]; F+=[[m*n,(j+1)%n,j] for j in range(n)]; return V,np.array(F)
def cone(a,b,r,n=28):
    a,b=np.array(a,float),np.array(b,float); t=(b-a)/np.linalg.norm(b-a); u=np.cross(t,[0,0,1.]); u=u if np.linalg.norm(u)>.1 else np.cross(t,[1.,0,0]); u/=np.linalg.norm(u); v=np.cross(t,u); w=np.linspace(0,2*np.pi,n,endpoint=False); V=np.r_[a+r*(np.cos(w)[:,None]*u+np.sin(w)[:,None]*v),[b],[a]]; return V,np.array([[j,(j+1)%n,n] for j in range(n)]+[[(j+1)%n,j,n+1] for j in range(n)])
def arcpts(c,ax,r,a0,a1,start):
    c,ax,start=map(lambda x:np.array(x,float),(c,ax,start)); v=np.cross(ax,start); t=np.radians(np.linspace(a0,a1,60)); return c+r*(np.cos(t)[:,None]*start+np.sin(t)[:,None]*v)
