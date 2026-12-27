"""Retention: largest tilt and skew of a roller whose inner end stands in the slot, by constrained optimisation on the exact 3-D surfaces,
plus the hand formula. Local frame at wheel angle q: y along the roller, s across (0 = seated, + towards the groove middle)."""
from geom import *
def tilt2d(c,e,h,rel=.2,L=13.8,out=.3,n=20001):
    """exact 2-D: chamfered rectangle in the slot; lateral position s0, tilt th; walls: raceway s=0 for y<yr-rel, -e beyond; ridge D+c for y>yr. h = depth below the ridge edge without the chamfer, seated;
    out = how far the roller has floated out of the slot"""
    y0=(L-11.8)/2; yr=y0+L/2-CH-h; yc=y0-out
    def free(th,s0):
        C,S=np.cos(th),np.sin(th); w=lambda y,s:(yc+y*C+s*S+0*y, s0+2+ -y*S+s*C)          # + tilt: outer end (y<0) goes to +s
        pts=[(L/2-CH,-2),(L/2,-2+CH),(L/2-CH,2),(L/2,2-CH),(-L/2+CH,-2),(-L/2+CH,2)]
        P_=[w(np.float64(y),s) for y,s in pts]; m=1e9
        for Y,S_ in P_: m=min(m, S_+(e if Y>yr-rel else 0)); m=min(m, D+c-S_ if Y>yr else 9)
        # raceway lower edge (yr-rel,0) and ridge edge (yr,D+c) against the roller sides
        for (Y,S_),sgn in (((yr-rel,0.),-1),((yr,D+c),1)):
            dy,ds=Y-yc,S_-s0-2; b=dy*S+ds*C; aa=dy*C-ds*S
            if abs(aa)<L/2-CH: m=min(m, sgn*b-2)
        return m
    best=0
    lo,hi=0.,.5
    for _ in range(30):
        t=(lo+hi)/2; ok=max(free(t,s) for s in np.linspace(-.2,1.2,1401))>=-1e-6*1; lo,hi=(t,hi) if ok else (lo,t)
    return lo
if __name__=="__main__":
    print("tilt: c gap to ridge, e set-back of the slot's outer wall, h depth, out = float")
    for c,e,h,o in ((.05,.02,1.5,.3),(.05,.02,2.,.3),(.05,.02,2.,.7),(.08,.04,2.,.3),(.08,.04,2.,.7),(.03,.01,2.,.3),(.05,.02,2.5,.7),(.05,.02,3.,.7)):
        t=tilt2d(c,e,h,out=o); print(c,e,h,o,"tilt %.2f deg (hand %.2f)  outer end moves in %.2f mm"%(np.degrees(t),np.degrees((c+e)/(h-o)),c+t*(11.5)))
    print("tolerance cases, h 2.0: length up to .27 short (h13), cover gap .3")
    for lab,c,e,o in (("nominal, full length",.05,.02,.3),("nominal, shortest roller",.05,.02,.57),("worst gaps, shortest roller",.08,.04,.57)):
        t=tilt2d(c,e,2.,out=o); print("  ",lab,"tilt %.1f deg, outer end %.2f mm, still inside the slot %.2f mm"%(np.degrees(t),c+t*11.5,2.-o))
    # skew against end faces: inner end on the convex slot bottom, outer end in the concave cover, section across the worm axis
    def grow(ps,Rm=51.,HL=6.9,w=1.8):
        S,C_=np.sin(ps),np.cos(ps); v=np.linspace(-w,w,2001); top=np.hypot(Rm+HL*C_-v*S,HL*S+v*C_).max(); bot=np.hypot(Rm-HL*C_-v*S,-HL*S+v*C_).min(); return top-bot
    g0=grow(0.); print("end play used up by skew:",{d:round(grow(np.radians(d))-g0,3) for d in (1,2,3,5,8)},"mm for deg")
