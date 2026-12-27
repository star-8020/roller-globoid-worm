"""Interference: worm against wheel while running and while the worm is lowered in along the centre line."""
import sys,time; from solids import *; from final import P; import numpy as np
from concurrent.futures import ProcessPoolExecutor
g_=np.radians(P['gdeg']); e=np.array([np.cos(g_),0,np.sin(g_)]); b2=np.cross(e,[0,-1.,0]); M=np.stack([e,[0,1.,0],-b2])
AXW=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0))
def wheel_tr(th,lift=0.):
    c,s=np.cos(th),np.sin(th); R=M@np.array([[c,s,0],[-s,c,0],[0,0,1.]]); t=M@np.array([0,-P['a']-lift,0.]); T=gp_Trsf(); T.SetValues(*[float(x) for r in range(3) for x in (*R[r],t[r])]); return T
_c={}
def job(k):
    th,l=k
    if not _c: 
        bx=BRepPrimAPI_MakeBox(gp_Pnt(-125,98,-40),gp_Pnt(125,165,40)).Shape(); _c['W']=boole(BRepAlgoAPI_Common,load('out/wheel.brep'),bx); _c['w']=load('out/worm.brep')
    c=boole(BRepAlgoAPI_Common,moved(_c['W'],wheel_tr(np.radians(th),l)),moved(_c['w'],turn(AXW,np.radians(th)*P['i'])),par=False); return th,l,sum(props(s) for s in solids(c))
if __name__=="__main__":
    J=[(0,0),(1.3,0),(2.9,0),(4.5,0),(6.1,0),(-1.7,0)]+[(0,l) for l in(3,6,10,14)]+[(4.5,l) for l in(4,9)]
    with ProcessPoolExecutor(4) as ex:
        for th,l,v in ex.map(job,J): print('wheel %.1f deg, worm lifted %.0f mm: overlap %.3f mm3'%(th,l,v),flush=True)
