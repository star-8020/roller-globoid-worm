"""Option hand-over: overlap check, weights, coloured STEP, picture.  OPT=<name> python3 ex.py <file stem>"""
import sys,pickle,os,time; from optP import *; from solids import *; from verify2 import Form,clearstep,pinline,Wh,Ro; from concurrent.futures import ProcessPoolExecutor
g_=np.radians(P['gdeg']); e=np.array([np.cos(g_),0,np.sin(g_)]); b2=np.cross(e,[0,-1.,0]); M=np.stack([e,[0,1.,0],-b2]); AXW=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0)); AXY=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,1,0)); AZ=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1))
def wt(th,lift=0.):
    c,s=np.cos(th),np.sin(th); R=M@np.array([[c,s,0],[-s,c,0],[0,0,1.]]); t=M@np.array([0,-P['a']-lift,0.]); T=gp_Trsf(); T.SetValues(*[float(x) for r in range(3) for x in (*R[r],t[r])]); return T
_c={}
def job(k):
    th,l=k
    if not _c: _c['W']=load(OD+'wheel.brep'); _c['w']=load(OD+'worm.brep')
    c=boole(BRepAlgoAPI_Common,moved(_c['W'],wt(np.radians(th),l)),moved(_c['w'],turn(AXW,np.radians(th)*P['i'])),par=False); return th,l,sum(props(s) for s in solids(c))
def rows(f,gam,step):
    Z1=int(round(f.z2/f.i)); out=[]
    for k in range(int((f.hi-f.lo)*f.i/step)+1):
        q=f.lo+k*step/f.i; Rm=Ro.from_rotvec(-f.e*(f.i*(q-gam))).as_matrix(); c,u=M@(Rm@(Wh(q)@f.C-f.O)),M@(Rm@(Wh(q)@f.u))
        out+=[(c+s_*u,u) for s_ in ((-5.95,5.95) if f.LR>20 else (-4.95,4.95) if f.LR>19 else (0.,))]
    A=[(rx(p,2*np.pi*k/Z1),rx(u,2*np.pi*k/Z1)) for k in range(Z1) for p,u in out]; return A,[(p*[-1,1,-1],u*[-1,1,-1]) for p,u in A]
def rx(p,w): c,s=np.cos(w),np.sin(w); return np.array([p[0],p[1]*c-p[2]*s,p[1]*s+p[2]*c])
def getrows():
    from conv import Form2
    f=Form2(N,dt=1.); gam=pickle.load(open(OD+'g.pkl','rb'))['gam']; return rows(f,gam,f.step)+(f.step,0,0)
if __name__=="__main__":
    sg_=-1 if P['a']<100 else 1; J=[(0,0),(2.1,0),(4.6,0),(6.8,0),(0,5*sg_),(0,11*sg_),(3.3,8*sg_),(3.3,16*sg_)]
    with ProcessPoolExecutor(2) as x:
        for th,l,v in x.map(job,J): print(f'  wheel {th} lifted {l}: overlap {v:.2f} mm3',flush=True)
