"""Second, separate check. Nothing is taken from geom.py except the dimensions and the roller spacing.
A cylinder is carried along the screw motion with rotation matrices; the rack flank and the worm flank are carved out of
straight probe lines parallel to x (what a tool of the worm's own form leaves). Then rollers are put in place and the
free distance to both carved flanks is measured in space."""
import numpy as np
from geom import Form,pitch,hertz
f=Form(); R=f.D/2; p=f.lead/2/np.pi; b=np.radians(f.beta); lam=np.arctan(f.lead/(2*np.pi*f.rho))
def rx(a): c,s=np.cos(a),np.sin(a); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
# roller at angle 0: straight below the axis, leaning by the flank angle about the direction of rolling
v=np.array([np.sin(lam),np.cos(lam),0]); down=np.array([0,0,-1.]); m=np.cross(v,down); m*=np.sign(m[0]); d0=np.cos(b)*down+np.sin(b)*m; P0=np.array([0,0,-f.rho])
def pose(a): M=rx(a); return M@P0+np.array([p*a,0,0]),M@d0
def carve(y,z,sgn,a0,half=.35,n=1401):
    """extreme x of all roller positions met by the line (.,y,z); sgn -1 rack side, +1 worm side"""
    def ext(aa):
        o=np.full(len(aa),np.nan)
        for i,a in enumerate(aa):
            C,d=pose(a); q=np.array([0,y,z])-C; e=np.array([1.,0,0]); qp=q-(q@d)*d; ep=e-(e@d)*d; A,B,Cc=ep@ep,qp@ep,qp@qp-R*R; D=B*B-A*Cc
            if D>=0: x=(-B+sgn*np.sqrt(D))/A; l=(q+x*e)@d; o[i]=x if abs(l)<=f.L/2+1.5 else np.nan
        return o
    aa=np.linspace(a0-half,a0+half,141); o=ext(aa)
    if np.all(np.isnan(o)): return np.nan
    k=np.nanargmax(sgn*o); aa=np.linspace(aa[max(k-1,0)],aa[min(k+1,140)],41); o=ext(aa); k=np.nanargmax(sgn*o)
    if 0<k<40 and np.isfinite(o[k-1]*o[k+1]): A_,B_,C_=o[k-1],o[k],o[k+1]; q=A_-2*B_+C_; return B_-(A_-C_)**2/8/q if abs(q)>1e-15 else B_
    return o[k]
wrap=np.radians(f.wrap); g=[]; cnt=0; s=pitch(f); da=s*np.cos(lam)/f.rho; al=np.arange(-14,15)*da+.013
print('roller  angle deg   free gap to rack / worm along the roller, um (min..max)'); 
for a in al:
    C,d=pose(a); G=[]
    for sg in (-1,1):
        for l in np.linspace(-f.Leff/2,f.Leff/2,5):
            # foot of the contact: follow the carved surface at a few points around it and take the least distance to the roller axis
            c=C+l*d; best=9
            side=np.cross(d,np.cross([p,-c[2],c[1]],d)); side/=np.linalg.norm(side); n=np.cross(d,side); n*=sg*np.sign(n[0]); q=c+R*n
            t=np.linspace(-.12,.12,5); r=[]
            for u in t:
                w=q+u*side; ang=np.arctan2(w[1],-w[2])
                if sg<0 and abs(ang)>wrap: r.append(9.); continue        # the rack ends here
                x=carve(w[1],w[2],sg,a); X=np.array([x,w[1],w[2]])-C; r.append(np.linalg.norm(X-(X@d)*d)-R)
            G.append(min(r))
    G=np.array(G)*1e3; rack=G[:5]; on=np.all(rack<1.); cnt+=on; g.append((np.degrees(a),rack.min(),rack.max(),G[5:].min(),G[5:].max(),on))
for x in g: print(f"{x[0]:7.1f}  rack {x[1]:9.3f}..{x[2]:9.3f}   worm {x[3]:7.3f}..{x[4]:7.3f}  {'loaded' if x[5] else '-'}")
print('rollers touching one rack tooth over their whole length:',cnt,' times 5 teeth =',5*cnt)
# load: every touching roller is pressed by the same axial shift; sum of the forces along x
Q=hertz(f.D,f.Leff,2000.)[0]; F=0
for x in g:
    if x[5]:
        C,d=pose(np.radians(x[0])); L=np.linspace(-1,1,21)*f.Leff/2; nn=[]
        for l in L: c=C+l*d; n=np.cross(d,[p,-c[2],c[1]]); nn.append(abs(n[0])/np.linalg.norm(n))
        F+=Q*np.mean(nn)
print(f'thrust at 2000 MPa, even sharing: {5*F/1e3:.0f} kN')
