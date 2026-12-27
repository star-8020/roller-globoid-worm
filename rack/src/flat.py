"""Flat rack flank (ordinary helical rack, or straight rack with the worm tilted by its lead angle: the contact is the same).
Two worm shapes are tried: the plain helicoid of the rollers, and that helicoid relieved along the tooth height until it is conjugate to the plane."""
from geom import *
def flat(rho,lead,starts,beta,D,L,Leff,length,pmax=2000.,relief=1.,P=None,face=60.):
    f=Form(rho=rho,lead=lead,starts=starts,beta=beta,D=D,L=L,Leff=Leff); s=pitch(f); da=s*np.cos(f.lam)/rho; b=np.radians(beta); l=np.linspace(-Leff/2,Leff/2,41); P=lead/starts
    n=np.array([np.cos(b)*np.cos(f.lam),-np.cos(b)*np.sin(f.lam),np.sin(b)])       # plane through the pitch line; flank +x
    fine=np.radians(np.linspace(-40,40,1601)); A,d,_=axis(f,fine,1); X=A[:,None]+l[None,:,None]*d[:,None]; A0,_,_=axis(f,0.,1); g=(X-A0)@n   # distance of roller axes from the plane parallel to the flank
    rel=g.min(0)*relief; G=g-rel; G-=G.min(); y=X[...,1]
    Q,dd=hertz(D,Leff,pmax); k=Q/Leff/dd**(10/9); T=[];N=[];Nh=[]
    nt=int(length/P)
    for ph in np.linspace(0,1,24,endpoint=False):
        al=(np.arange(-12,13)+ph)*da; gi=np.array([[np.interp(a,fine,G[:,j]) for j in range(len(l))] for a in al]); q=k*np.clip(dd-gi,0,None)**(10/9); T.append(q.mean(1).sum()*Leff*n[0]); N.append((q.max(1)>0).sum()); Nh.append((q.mean(1)>.5*k*dd**(10/9)).sum())
    T=np.array(T); return T.mean()/1e3,T.min()/1e3,np.mean(N),np.mean(Nh),nt,s,np.degrees(np.arctan(np.sin(f.lam)/np.tan(b))),f
if __name__=="__main__":
    print('case | thrust per tooth kN mean/min | rollers touching per tooth | more than half loaded | teeth | total mean/min kN | skew of contact line to roller')
    m=10.; ln=np.radians(19.5283); r3=3*m/2/np.sin(ln)
    for nm,a in {'flat, own dimensions (lead 9.9 deg)':(40,44,2,15,4,11.8,10.4,110),'bought rack m10, 19.53 deg, 20 deg, 3 starts':(r3,3*np.pi*m/np.cos(ln),3,20,4,11.8,10.4,110),'flat, single start (5 deg)':(40,22,1,15,4,11.8,10.4,110),'flat, single start, 20 deg flank':(40,22,1,20,4,11.8,10.4,110)}.items():
        for r in (0.,.5,1.):
            t=flat(*a,relief=r); print(f"{nm}, relief {r}: {t[0]:.2f}/{t[1]:.2f} | {t[2]:.1f} | {t[3]:.1f} | {t[4]} | {t[0]*t[4]:.1f}/{t[1]*t[4]:.1f} | {t[6]:.0f} deg | rho {a[0]:.1f} thread {t[7].t:.1f}")
