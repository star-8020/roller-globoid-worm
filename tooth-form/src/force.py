"""Forces on the worm, back-driving and table deflection. Present form and finalists treated the same way."""
from opt6 import *; from verify import run
E=206e3
def force(k,v,w=None,name='',present=False):
    a,i,z2,D,L,w=k; b,g,t0,lo,hi,r2,zc=v; r=run(a,r2,i,z2,g,b,t0,lo,hi,D,L,w,quiet=False,zc=zc); T=r[:,0].mean(); f=r[:,4:10].mean(0)/T          # per N m of wheel torque
    e=np.array([np.cos(g),0,np.sin(g)]); b2=np.cross(e,[0,-1.,0]); ax=f[:3]@e; wt=f[3:]@e/1e3; Q=r[:,10].mean()/T
    print(f"{name}: worm torque per wheel torque {abs(wt):.4f} (ideal {1/i:.4f}); normal roller force {Q:.2f} N per N m; axial {abs(ax):.2f} N per N m")
    xb=a and r2*np.sin(d(hi))+ (8 if not present else 8); X=np.array([-(xb+29),xb+44.])                       # needle, ZARN middle
    # radial force at the worm axis and its moment -> two bearings
    F=np.array([f[1],f[:3]@b2]); M=f[3:]; b1=np.array([0,-1.,0]); Fv=f[:3]-ax*e; Mv=M-(M@e)*e      # M = sum x e x F  -> F_i
    Rr=np.linalg.solve(np.array([[1,1],X]),np.stack([Fv,np.cross(Mv,e)]))   # radial reactions (2x3): sum F, sum x F = M x e
    R=np.linalg.norm(Rr,axis=1); print('   resultant radial on worm N per N m',Fv.round(2),'moment',Mv.round(0)); th=np.linspace(-d(hi),d(hi),801); 
    # shaft bending by energy: load taken at one point (its axial position)
    z0,z1=r2*np.sin(d(lo)),r2*np.sin(d(hi))
    xs=np.linspace(X[0],X[1],4001); root=lambda x: np.where(np.abs(x)<xb,a-np.sqrt((r2+L/2+2.5)**2-np.minimum(np.abs(x),xb)**2),22.5); I=np.pi/4*root(xs)**4
    bl=np.clip((xs-z0)/(z1-z0),0,1)[:,None]; Mb=(1-bl)*Rr[0]*(xs[:,None]-X[0])+bl*Rr[1]*(X[1]-xs[:,None]); cb=np.trapezoid((Mb**2).sum(1)/E/I,xs)                                            # mm per (N/Nm)^2 -> energy
    ka,kr=1446e3,1/(1/870e3+1/5000e3); csup=(ax**2/ka+(R**2/kr).sum()+cb)/1e3                 # rad per N m
    pr=(ax**2/ka/1e3,(R**2/kr).sum()/1e3,cb/1e3)
    # contact stiffness, both rows, raceways 12 um too narrow
    m=mk(v,k,True) if not present else Mesh(generated(a,r2,i,g,d(b),d(t0),1,L,zmax=w/2*1.1)[0],a,r2,i,z2,g,d(lo),d(hi),D,L,w,nz=45,nth=61,ns=71)
    from scipy.optimize import brentq
    Q0,d0=hertz(D,L,2000.); 
    def Tq(x,nph=12):       # torque of one row when pressed x mm (at pitch), mean over the mesh
        o=np.zeros((nph,3)); return row(m,x)
    pre=.012/2/np.cos(d(b)); h=.0005; k1=2*(row(m,pre+h)-row(m,pre-h))/(2*h/r2)            # N m/rad, both rows, at rest
    lift=row(m,2*pre)
    kt=288*3600*180/np.pi*(m.w/54)*(1 if True else 1)                                       # tooth + thread bending as in table-sizing (N m/rad)
    c=1/k1+1/kt+csup; defl=2000*c*400*1e3
    print(f"   stiffness N m/arcsec: contact {k1/206265:.0f}, support {1/csup/206265:.0f}; compliance split axial/radial bearing/shaft bending {np.round(np.array(pr)*1e9,2)} nrad/Nm; deflection 5 kN x 400 mm {defl:.0f} um; opposite row leaves at {lift:.0f} N m; radial bearing loads at 1000 N m {R*1000} N")
    pl=row(m,pre)*Q; rh=(a-r2*np.cos(d(np.linspace(lo,hi,50)))).mean()                       # preload normal force per row
    for TT in (300,1000,T if False else r[:,0].min()):
        ef=[]
        for hi_ in (0,1):
            mu=.0075; lossm=mu*rh*(TT*Q+pl)/1e3; lossb=(.6,1.8)[hi_]+.003*24*R.sum()*TT/1e3; ef.append(1-(lossm+lossb)/(TT/i))
        print(f"   back-driving at {TT:.0f} N m: {100*ef[0]:.0f}..{100*ef[1]:.0f} %",end='')
    for hi_ in (0,1):
        f0=lambda TT: TT/i-(.0075*rh*(TT*Q+2*pl)/1e3+(.6,1.8)[hi_]+.003*24*R.sum()*TT/1e3)
        print(f" | start torque {brentq(f0,.1,1e5):.0f}" if f0(1e5)>0 else " | does not start",end='')
    print(); return r
def row(m,x,nph=16):
    """mean torque of one row when the tooth is pressed x mm at the pitch radius"""
    Q0,d0=hertz(m.D,m.L,2000.); ks=Q0/d0**(10/9); tp=2*np.pi/m.z2; rho=m.a-m.r2*np.cos(m.th); rm=rho.min(); T=0
    for p in range(nph):
        xx=(p+.5)/nph*tp; t=np.arange(np.ceil((m.lo-xx)/tp),np.floor((m.hi-xx)/tp)+1)*tp+xx
        f=np.clip((t-m.lo)/(m.th[1]-m.th[0]),0,len(m.th)-1-1e-9); j=f.astype(int); b=(f-j)[:,None,None]; g=m.G[j]*(1-b)+m.G[j+1]*b; l=m.Lv[j]*(1-b)+m.Lv[j+1]*b; rr=(rho[j]*(1-b[:,0,0])+rho[j+1]*b[:,0,0])[:,None]
        al=np.arcsin(np.clip(m.z/rr,-.97,.97)); da=np.gradient(al,axis=1); q=ks*np.clip(x*l/m.r2-g,0,None)**(10/9); T+=((q*l).mean(-1)*da).sum()*rm/(1.03*m.D)/1e3
    return T/nph
PRES=((200,20,40,4,10.4,54),np.array([16,0.,-12,-15,15,148.,0.]))
if __name__=="__main__":
    force(*PRES,name='present',present=True)
    H=((200,20,40,4,10.4,56),np.array([11.1,d(3.10),24.2,17,43,147.,0.])); force(*H,name='hand')
