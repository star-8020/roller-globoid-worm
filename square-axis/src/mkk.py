s=open('gen.py').read()
a=s.index("@njit(cache=True)\ndef carry("); b=s.index("@njit(cache=True)\ndef vel(")
s=s[:a]+'''@njit(cache=True)
def carry(x,q,th,a,cg,sg,i):
    """square axis; the raceway is laid out by turning the seat line by sg*q about a centre at height cg (sg=1, cg=0: the wheel's own motion; sg small: cylinder)"""
    k=sg*q; c=np.cos(k); s=np.sin(k); y=x[1]-cg; X0=x[0]*c+y*s; Y=-x[0]*s+y*c+cg-a; w=i*(th-q); cw=np.cos(w); sw=np.sin(w); B=Y*cw-x[2]*sw+a; C=x[2]*cw+Y*sw
    return toT(np.array([X0,B,C]),th,a)
'''+s[b:]
s=s.replace("cr=np.array([-sg*Y[1], sg*Y[0]-cg*Y[2], cg*Y[1]])*i","cr=np.array([0.*Y[1], -Y[2], Y[1]])*i")
s=s.replace("d=X[0]*cg+X[2]*sg; X[0]-=d*cg; X[2]-=d*sg; X/=","d=X[0]; X[0]-=d; X/=")
a=s.index("def cs("); b=s.index("@njit(cache=True)\ndef field(")
s=s[:a]+'''def cs(x0,x1,x2,q,cw,sw,ct,st,a,cg,sg):
    k=sg*q; c=np.cos(k); s=np.sin(k); y=x1-cg; X=x0*c+y*s; Y=-x0*s+y*c+cg-a
    B=Y*cw-x2*sw+a; C=x2*cw+Y*sw
    return X*ct-B*st,X*st+B*ct,C
'''+s[b:]
for q in("q1+e1","q1","q"): s=s.replace("np.cos(%s),np.sin(%s),"%(q,q),"%s,"%q)
a=s.index("        qs=np.linspace(s.lo,s.hi,25)"); b=s.index("    def run(s")
s=s[:a]+'''        qs=np.linspace(s.lo,s.hi,25); sp=[]; W=[]
        for q in qs:
            for y in(-s.LR/2,0,s.LR/2):
                p=s.P+y*s.u; e=1e-5; A=carry(p,q,0.,a,s.cg,s.sg,s.i); B=carry(p,q+e,0.,a,s.cg,s.sg,s.i); U=carry(p+s.u,q,0.,a,s.cg,s.sg,s.i)-A; v=(B-A)/e/s.i; sp.append(np.linalg.norm(v-(v@U)*U)); W.append((A[0],np.hypot(A[1]-a,A[2]),y))
        W=np.array(W); s.step=(D+gap)/min(sp); s.vm=max(np.hypot(r,s.i*w[1]) for w in W if w[2]==0); s.rpm=4000/s.vm*60/2/np.pi; e=W[W[:,2]!=0]; s.rin,s.rout,s.x0,s.x1=e[:,1].min(),e[:,1].max(),e[:,0].min(),e[:,0].max()
'''+s[b:]
s=s.replace("nt=None,ns=None,nw=7,LR=None,gap=.1):","nt=None,ns=None,nw=7,LR=None,gap=.1,kap=1.):").replace("s.cg,s.sg=np.cos(d(gdeg)),np.sin(d(gdeg))","s.sg=float(kap); s.cg=r*(1-1/s.sg)")
open('genk.py','w').write(s)
e=open('elast.py').read().replace("import gen; from gen import carry,E2","import genk as gen; from genk import carry,E2")
open('elk.py','w').write(e)
