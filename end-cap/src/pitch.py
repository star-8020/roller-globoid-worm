"""smallest centre pitch along the turn for a given true gap between roller cylinders (axis segments +-5.7)"""
from turn import *
def segd(p,u,q,v,h=5.7):
    d=p-q;b=(u*v).sum(-1);e=(d*u).sum(-1);f=(d*v).sum(-1);den=1-b*b
    s=np.where(den>1e-12,(b*f-e)/np.where(den>1e-12,den,1),0);s=np.clip(s,-h,h)
    for _ in range(60): t=np.clip(b*s+f,-h,h);s=np.clip(b*t-e,-h,h)
    return np.linalg.norm(d+u*s[...,None]-v*t[...,None],axis=-1)
def need_pitch(C,u,g,at):
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))]; ev=lambda q:(np.stack([np.interp(q,s,C[:,k]) for k in range(3)],-1),np.stack([np.interp(q,s,u[:,k]) for k in range(3)],-1))
    lo=np.full(len(at),3.5); hi=np.full(len(at),8.); p,a=ev(at)
    for _ in range(18):
        m=(lo+hi)/2; q,b=ev(at+m); ok=segd(p,a,q,b)>=4+g; hi=np.where(ok,m,hi); lo=np.where(ok,lo,m)
    return hi,s
if __name__=="__main__":
    for nm in 'AB':
        T=Turn(nm); v=np.load(f'./work/v_{nm}.npy'); C,u,f,r,n=T.curve(v)
        # continue 12 mm down the slot
        z=np.linspace(0,14,60)[1:]; C2=np.r_[C,C[-1]+np.c_[-z,0*z,0*z]]; u2=np.r_[u,np.repeat(u[-1:],len(z),0)]
        L=np.linalg.norm(np.diff(C,axis=0),axis=1).sum(); at=np.linspace(0,L,60)
        for g in (0.,.1): h,s=need_pitch(C2,u2,g,at); print(nm,'gap',g,'pitch',np.round(h[::6],2),'max',h.max().round(2),'rollers in turn',round(np.trapezoid(1/h,at),1),'of length',L.round(1))
