"""Cylindrical roller worm on a rack that wraps the worm (a slice of a long nut). All lengths mm.
Axes: x = worm axis = travel. Around the axis: angle al, 0 points straight down into the rack.
A point at radius r and angle al is (x, r sin al, -r cos al). Worm axis at z = 0, rack below.
Relative motion of worm and rack is a screw of reduced pitch p = lead/2pi about x."""
import numpy as np
from dataclasses import dataclass
E_=206e3/(1-.3**2)
def hertz(D,L,p0):            # load and approach of the two raceways (Palmgren), same formula as src/ of this repository
    Q=p0**2*np.pi*(D/2)/(E_/2)*L; return Q,2*3.84e-5*Q**.9/L**.8
@dataclass
class Form:
    rho:float=40.; lead:float=44.; starts:int=2; beta:float=15.; D:float=4.; L:float=11.8; Leff:float=10.4; wrap:float=45.; length:float=110.; gap:float=.1; clear:float=.4
    @property
    def p(s): return s.lead/2/np.pi
    @property
    def lam(s): return np.arctan(s.p/s.rho)
    @property
    def P(s): return s.lead/s.starts                                   # axial pitch
    @property
    def t(s): return (s.P*np.cos(s.lam)-2*s.D/np.cos(np.radians(s.beta)))/2   # normal thickness of rack tooth = worm thread at the pitch radius
    @property
    def h(s): return s.L/2*np.cos(np.radians(s.beta))                    # radial half height of the roller
def axis(f,al,side):
    """roller at worm angle al on one flank of the rack tooth centred at x = p*al (side=+1: flank facing +x).
    returns pitch point, unit axis (outward, towards the rack), unit direction of rolling"""
    al=np.asarray(al,float); b=np.radians(f.beta); o=np.zeros_like(al); O=np.ones_like(al)
    r=np.stack([o,np.sin(al),-np.cos(al)],-1); t=np.stack([o,np.cos(al),np.sin(al)],-1); X=np.stack([O,o,o],-1)
    v=(np.sin(f.lam)*X+np.cos(f.lam)*t); m=np.cos(f.lam)*X-np.sin(f.lam)*t          # m: normal to the helix, tangent to the cylinder
    # tooth gets wider outwards (towards its root in the rack), so the flank leans to +m on the +x side
    d=np.cos(b)*r+side*np.sin(b)*m; w=(f.t/2+f.D/2/np.cos(b))/np.cos(f.lam)
    return np.stack([f.p*al+side*w,f.rho*np.sin(al),-f.rho*np.cos(al)],-1),d,v
def normals(f,P,d,l,side):
    """common normal of worm, roller and rack at distance l along the roller: perpendicular to the roller axis and to the sliding velocity there.
    points away from the rack tooth"""
    C=P[...,None,:]+l[:,None]*d[...,None,:]; v=np.stack([np.full(C.shape[:-1],f.p),-C[...,2],C[...,1]],-1)   # v = p x + x cross C
    n=np.cross(np.broadcast_to(d[...,None,:],v.shape),v); n/=np.linalg.norm(n,axis=-1,keepdims=True); return C,n*np.sign(n[...,:1])*side,v
def pitch(f):
    """smallest centre distance (along the pitch helix) that keeps neighbouring rollers f.gap apart"""
    from scipy.optimize import brentq
    l=np.linspace(-f.L/2,f.L/2,41)
    def g(s):
        da=s*np.cos(f.lam)/f.rho; A,d,_=axis(f,0.,1); B,e,_=axis(f,da,1); w=np.linspace(-1,1,3)
        a=A+l[:,None]*d; b=B+l[:,None]*e; return np.sqrt(((a[:,None]-b[None])**2).sum(-1).min())-f.D-f.gap
    return brentq(g,f.D*.9,f.D*2)
