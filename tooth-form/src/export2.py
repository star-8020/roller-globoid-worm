"""STEP files with names and colours."""
from OCP.STEPCAFControl import STEPCAFControl_Writer
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ColorSurf
from OCP.TDataStd import TDataStd_Name
from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
from OCP.TopLoc import TopLoc_Location
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader
import os
from pic2 import *
class Doc:
    def __init__(s, name):
        s.d = TDocStd_Document(TCollection_ExtendedString("MDTV-XCAF")); s.S = XCAFDoc_DocumentTool.ShapeTool_s(s.d.Main()); s.C = XCAFDoc_DocumentTool.ColorTool_s(s.d.Main()); s.root = None; s.name = name
    def nm(s, l, n): TDataStd_Name.Set_s(l, TCollection_ExtendedString(n))
    def part(s, shp, n, c): l = s.S.AddShape(shp, False); s.nm(l, n); s.C.SetColor(l, Quantity_Color(*c, Quantity_TOC_sRGB), XCAFDoc_ColorSurf); return l
    def asm(s, n): l = s.S.NewShape(); s.nm(l, n); return l
    def put(s, a_, l, n, t=None): c_ = s.S.AddComponent(a_, l, TopLoc_Location(t) if t is not None else TopLoc_Location()); s.nm(c_, n); return c_
    def write(s, f):
        s.S.UpdateAssemblies(); Interface_Static.SetCVal_s("write.step.schema", "AP214IS"); w = STEPCAFControl_Writer(); w.SetColorMode(True); w.SetNameMode(True); assert w.Transfer(s.d, STEPControl_AsIs); w.Write(f)
def read(f): r = STEPControl_Reader(); assert int(r.ReadFile(f)) == 1; r.TransferRoots(); return r.OneShape()
def report(f):
    s = read(f); S = solids(s); v = [props(x) for x in S]; print(os.path.basename(f), round(os.path.getsize(f)/1e6, 2), "MB; solids", len(S), "all valid", all(valid(x) for x in S), "faces", len(shapes(s, TopAbs_FACE)), "volume cm3", round(sum(v)/1e3, 2)); return s

COL=dict(worm=(.80,.84,.88),wheel=(.72,.82,.95),A=(.95,.45,.19),B=(.15,.49,.88))
def place(X,U):
    t=gp_Trsf(); t.SetTransformation(gp_Ax3(gp_Pnt(*map(float,X)),gp_Dir(*map(float,U))),gp_Ax3(gp_Pnt(0,0,0),gp_Dir(0,0,1))); return t
if __name__=="__main__":
    O='./wide-wrap/'; W_=solids(load('out/wheel.brep'))[0]; w_=solids(load('out/worm.brep'))[0]
    for s_,n in ((w_,'worm'),(W_,'wheel')): d_=Doc(n); d_.part(s_,n+'320 outward-facing raceways',COL[n]); d_.write(O+n+'-320_new-form.step')
    ro=revolve([(0,0,-5.9),(1.8,0,-5.9),(2,0,-5.7),(2,0,5.7),(1.8,0,5.9),(0,0,5.9)],AZ); d_=Doc('asm'); A=d_.asm('roller worm 320, new form (layout only, no return ways)')
    d_.put(A,d_.part(w_,'worm',COL['worm']),'worm'); d_.put(A,d_.part(W_,'wheel',COL['wheel']),'wheel',wt(0.))
    for S_,n in ((A2,'A'),(B2,'B')):
        l=d_.part(ro,'needle roller 4x11.8 '+n,COL[n]); [d_.put(A,l,f'{n}{k}',place(p,u)) for k,(p,u) in enumerate(S_)]
    d_.write(O+'assembly-320_new-form.step')
    for n in ('worm-320_new-form','wheel-320_new-form','assembly-320_new-form'): report(O+n+'.step')
