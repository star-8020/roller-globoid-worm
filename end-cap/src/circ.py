"""Closed circuits with the new turns, roller positions, distances. loop A1: raceway A start 1, + turn A, slot, - turn (= B turn flipped)"""
from pitch import *
from cap import loadturn
FL=np.array([-1,1,-1.])
def loop(nm):
    q=np.radians(np.linspace(-15,15,1401)); C0,u0=rowpt(q,nm); er=C0*[0,1,1]; u0=u0*np.sign((u0*er).sum(1))[:,None]
    o='B' if nm=='A' else 'A'; T,V=loadturn(nm),loadturn(o); C1,u1,*_=T.curve(T.v,500,160); C2,u2,*_=V.curve(V.v,500,160); C2,u2=C2*FL,u2*FL
    z=np.linspace(0,1,400)[1:-1,None]; Cs=C1[-1]*(1-z)+C2[-1]*z; us=np.repeat(u1[-1:],len(z),0)
    assert np.linalg.norm((C1[-1]-C2[-1])[1:])<1e-6 and np.linalg.norm(u1[-1]-u2[-1])<1e-6
    C=np.r_[C0,C1[1:],Cs,C2[::-1][:-1]]; u=np.r_[u0,u1[1:],us,u2[::-1][:-1]]; tag=np.r_[np.zeros(len(C0)),np.ones(len(C1)-1),2*np.ones(len(Cs)),3*np.ones(len(C2)-1)]
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.r_[C,C[:1]],axis=0),axis=1))]; return C,u,s,tag
class Loop:
    def __init__(s,nm,g):
        s.C,s.u,s.s,s.tag=loop(nm); s.L=s.s[-1]; s.CC,s.UU=np.r_[s.C,s.C[:1]],np.r_[s.u,s.u[:1]]; at=np.linspace(0,s.L,1500,endpoint=False); lo=np.full(1500,3.9); hi=np.full(1500,7.5); p,a=s.ev(at)
        for _ in range(16): m=(lo+hi)/2; q,b=s.ev(at+m); ok=segd(p,a,q,b)>=4+g; hi=np.where(ok,m,hi); lo=np.where(ok,lo,m)
        # smooth upper envelope of the needed pitch, density 1/p
        from scipy.ndimage import maximum_filter1d,gaussian_filter1d
        s.at=np.r_[at,s.L]; k=int(2.6/(s.L/1500)); P=gaussian_filter1d(maximum_filter1d(hi,2*k+1,mode='wrap'),k,mode='wrap'); s.need=hi; s.P=np.r_[P,P[0]]; s.W=np.r_[0,np.cumsum((1/s.P[1:]+1/s.P[:-1])/2*np.diff(s.at))]; s.n=162; s.max=float(np.trapezoid(1/np.r_[hi,hi[0]],s.at))
    def ev(s,q): q=np.mod(q,s.L); f=lambda A:np.stack([np.interp(q,s.s,A[:,k]) for k in range(3)],-1); U=f(s.UU); return f(s.CC),U/np.linalg.norm(U,axis=-1,keepdims=True)
    def rollers(s,ph): g=np.interp((np.arange(s.n)+ph)*s.W[-1]/s.n,s.W,s.at); C,u=s.ev(g); return C,u,s.tag[np.clip(np.searchsorted(s.s,np.mod(g,s.L),'right')-1,0,len(s.tag)-1)],g
if __name__=="__main__":
    Ls={}
    for nm in 'AB':
        L=Ls[nm]=Loop(nm,.1); d=[np.diff(L.s)[L.tag==k].sum().round(1) for k in range(4)]; w=np.interp(np.cumsum(d),L.at,L.W); w=np.diff(np.r_[0,w])
        print(nm,'length',round(L.L,1),'parts raceway/turn/slot/turn',d,'rollers (gap .1)',L.n,'touching bound',round(L.max,1),'per part',w.round(1))
        m=9
        for ph in np.linspace(0,1,21):
            C,u,t,g=L.rollers(ph)
            for k in (1,2,3): m=min(m,(segd(C,u,np.roll(C,-k,0),np.roll(u,-k,0),5.7)-4).min())
        print('  smallest true gap between rollers of the loop',round(m,3))
    # different loops against each other
    m=9.; X={}
    for a in np.linspace(0,1,8,endpoint=False):
        for nm in 'AB': X[nm,a]=Ls[nm].rollers(a)[:2]
    h=np.array([1,-1,-1.]); 
    for a in np.linspace(0,1,8,endpoint=False):
        for b in np.linspace(0,1,8,endpoint=False):
            for (n1,f1),(n2,f2) in ((('A',1),('B',1)),(('A',1),('B',h)),(('A',1),('A',h)),(('B',1),('B',h))):
                C,u=X[n1,a]; D,v=X[n2,b][0]*f2,X[n2,b][1]*f2; i_,j_=np.where(np.linalg.norm(C[:,None]-D[None],axis=2)<18)
                if len(i_): m=min(m,(segd(C[i_],u[i_],D[j_],v[j_],5.7)-4).min())
    print('smallest gap between rollers of different loops',round(m,3))
    np.savez('./work/loops.npz',**{f'{nm}_{k}':v for nm in 'AB' for k,v in zip('Cug',(Ls[nm].rollers(0.)[0],Ls[nm].rollers(0.)[1],Ls[nm].rollers(0.)[3]))})
