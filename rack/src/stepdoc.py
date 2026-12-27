from solids import *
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

