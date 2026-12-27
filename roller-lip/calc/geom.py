"""Lip geometry: where the ridge can stand, how much tooth contact is left, how many rollers fit, torque in the slice model.
y = position along the roller axis, + towards the worm core (inner end). Present roller: y -5.9..5.9."""
from base import *
import flank as fk
from flank import Loop, family
from scipy.interpolate import RegularGridInterpolator as RI
from scipy.optimize import brentq
CO,SI=np.cos(pa),np.sin(pa)
CH=.2                                                   # end chamfer of the roller, assumed
def F_of(yr,c): return r2+yr*CO-(D/2+c)*SI*1.0          # wheel radius of the ridge edge at roller coordinate yr (q=0; checked below)
def tip(F,cl,z,th=np.radians(np.linspace(-16,16,65)),tt=(-2.1,0,2.1)):
    """largest wheel radius the tooth tip may have at height z, so that it clears the turned ridge top (arc F about the wheel axis) by cl"""
    out=np.full(z.shape,1e9)
    for w in tt:
        for t in th:
            f=lambda r: np.sqrt((a-(r*np.cos(t)-w*np.sin(t)))**2+z**2)-(a-np.sqrt(F**2-(r*np.sin(t)+w*np.cos(t))**2))-cl
            lo,hi=np.full(z.shape,140.),np.full(z.shape,170.)
            for _ in range(40):
                m=(lo+hi)/2; ok=f(m)>0; lo=np.where(ok,m,lo); hi=np.where(ok,hi,m)
            out=np.minimum(out,lo)
    return out
Q5=np.radians(np.linspace(-15,15,121)); Z5=np.linspace(-26.5,26.5,54)
_f=None
def gapfun():
    """gap(q,z,y) of the pure-motion flank, wide in y"""
    global _f
    if _f is None:
        from dataclasses import replace
        d=replace(P,L=14.); pp,qg,zg,Rg,Fm=family(d,121); t=tq(qg[:,None],zg[None]); Tg=Fm/NF(t)[:,:,None]; G=(Tg-Tg.min(0)[None])*NF(t)[:,:,None]
        _f=RI((qg,zg,Rg/CO),G,bounds_error=False,fill_value=None)
    return _f
def torque(L,y0,F,cl,pitch,half=None,nphi=72,ny=28,ytop=None):
    """present load model (2000 MPa) with contact only where the tooth exists: from the outer end to the tooth tip. returns min, mean N m, mean loaded rollers, contact length range"""
    from dataclasses import replace
    import contact
    d=replace(P,fill=pitch/D,half=half or P.half); d0,Q0=fk.d0q0(d); kl=Q0/d0**(10/9)/d.L          # N/mm per mm^(10/9)
    y1,y2=y0-L/2+CH,y0+L/2-CH; y=y1+(np.arange(ny)+.5)*(y2-y1)/ny; dy=y[1]-y[0]; f=gapfun(); zt=np.linspace(-30,30,121)
    rt=tip(F,cl,zt)-.2 if F else np.full(zt.shape,1e9)                  # .2 mm tip edge rounding carries nothing
    T_,N_,LC=[],[],[]
    for th,Qq,zz,al in fk.rollers(d,p,False,nphi):
        g=f(np.stack(np.broadcast_arrays(Qq[:,None],zz[:,None],y[None]),-1))
        # wheel radius of the tooth-side contact point at y: the roller line is at worm angle al; radius from the worm axis r1-y*CO.. (throat arc)
        rw=r1-y[None]*CO+D/2*SI; z_=rw*np.sin(al)[:,None]; rad=a-rw*np.cos(al)[:,None]           # tooth side point is shallower by D/2 sin(pa)
        on=rad<=np.interp(z_,zt,rt)
        LC.append(on.sum(1)*dy); g=np.where(on,g,9.)
        dl=g.min()+d0; q=kl*dy*np.clip(dl-g,0,None)**(10/9); s=q.sum(1); T_.append(s.sum()); N_.append((s>.05*Q0).sum())
    ct=CO*np.cos(np.arctan(r2/(i*r1)))*r2/1e3; LC=np.concatenate(LC); return min(T_)*ct,np.mean(T_)*ct,np.mean(N_),LC.min(),LC.mean()
def pitch(L,y0,gap=.1,q=0.):
    """centre pitch at wheel angle q for which neighbours on the raceway keep the gap (exact 3-D distance of the two axis segments)"""
    h1,h2=y0-L/2+CH,y0+L/2-CH; yy=np.linspace(h1,h2,81)
    def seg(dq):
        A=line_(q-dq/2,yy); B=line_(q+dq/2,np.array([h1,h2])); u=(B[1]-B[0])/np.linalg.norm(B[1]-B[0]); s=np.clip((A-B[0])@u,0,h2-h1); return np.linalg.norm(A-B[0]-s[:,None]*u,axis=1).min()
    dq=brentq(lambda v: seg(v)-D-gap,.003,.0065); return np.linalg.norm(line_(q-dq/2,np.array([0.]))-line_(q+dq/2,np.array([0.])))
def line_(q,y): X,n,u,t=row(np.full(np.shape(y),q),np.asarray(y,float)); return rx(X,-i*q)
if __name__=="__main__":
    X,n,u,t=row(np.radians(np.array([0.,8,15])),np.array([5.7]*3)); W=X-n*(D/2+.05)+O; print("ridge edge wheel radius: exact",np.hypot(np.hypot(W[:,0],W[:,1]),0).round(3),"formula",round(F_of(5.7,.05),3))
    print("gap function check, present form: torque with full roller, sheet pitch 4.2:",np.round(torque(10.4+2*CH,0.,None,0,4.2),1),"(capacity_pure.py gives ~765 / 1200)")
    for q in (0,7.5,15): print("pitch for 0.1 gap at q",q,[round(pitch(L,y0,q=np.radians(q)),3) for L,y0 in ((11.8,0),(13.8,1),(15.8,2))])
    p0=pitch(11.8,0.)
    b=torque(11.8,0.,None,0,p0); print("no lip, 11.8, non-overlapping:",np.round(b,2))
    for L in (11.8,13.8,15.8):
        y0=(L-11.8)/2; pc=pitch(L,y0)
        for h in (1.5,2.,2.5,3.):
            yr=y0+L/2-CH-h; F=F_of(yr,.05)
            if yr>7.7: continue
            r=torque(L,y0,min(F,155.8),.4,pc); print(L,"h",h,"ridge y %.1f F %.2f tip z0 %.2f z21 %.2f"%(yr,F,*tip(F,.4,np.array([0.,21.]))),"pitch %.2f"%pc,np.round(r,2),"min %.0f%% mean %.0f%%"%(100*r[0]/b[0],100*r[1]/b[1]))
