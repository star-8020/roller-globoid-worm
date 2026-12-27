"""Flat outlines for laser cutting and CNC milling: ../dxf"""
import ezdxf, numpy as np, os
from parts import *
os.makedirs("../dxf",exist_ok=True); pol=lambda r,d:(r*np.cos(np.radians(d)),r*np.sin(np.radians(d)))
def new(): d=ezdxf.new("R2010",units=4); return d,d.modelspace()
def save(d,n): d.saveas("../dxf/%s.dxf"%n)
d,m=new(); a1,a0=A1-3,A0+3; e=np.degrees(np.arcsin(0))
# arm: wedge edges are straight lines from r 40 (inside the disc) to r 228 along the rays; they meet the disc of r 61 on the rays
m.add_line(pol(61,a1),pol(228,a1)); m.add_arc((0,0),228,a0,a1); m.add_line(pol(228,a0),pol(61,a0)); m.add_arc((0,0),61,a1,360+a0); m.add_circle((0,0),40.1); [m.add_circle(pol(48.5,36*k),2.75) for k in range(10)]; [m.add_circle(pol(212,q),3.4) for q in(-22,-2.5,17)]; [m.add_circle(pol(172,q),2.5) for q in(-16,11)]; save(d,"03_부채팔_t14")
d,m=new(); m.add_arc((0,0),R,A0,A1); m.add_arc((0,0),190,A0,A1); [m.add_line(pol(190,q),pol(R,q)) for q in(A0,A1)]; [m.add_circle(pol(212,q),5) for q in(-22,-2.5,17)]; m.add_point((0,0)); save(d,"04_부채테_t14")
d,m=new(); m.add_lwpolyline([(W0,D0),(W1,D0),(W1,D1),(W0,D1)],close=True); m.add_circle((0,0),30); [m.add_circle(pol(93,45+90*k),3.4) for k in range(4)]
for x in(XL-TC/2,XR+TC/2):
    for y in(A-45,A+45): m.add_lwpolyline([(x-5.5,y-12,0,0,0),(x-5.5,y+12,0,0,-1),(x+5.5,y+12,0,0,0),(x+5.5,y-12,0,0,-1)],close=True)
save(d,"01_받침판_t30")
for f in os.listdir("../dxf"): a=ezdxf.readfile("../dxf/"+f).audit(); print(f,"errors",len(a.errors))
