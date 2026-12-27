"""How much of each roller is covered on both flat sides (wall within 0.25 mm) along the turn: worm side (-) and cap side (+)"""
from chk import *
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
nm=sys.argv[1]; T=loadturn(nm); C,u,f,r,n1=T.curve(T.v,240,80); t=np.gradient(C,axis=0); m=np.cross(u,t); m/=np.linalg.norm(m,axis=1)[:,None]; m*=np.sign(m[0,0]); S=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))]
from enc import *
M={k:closed(load(O+k+'.brep')) for k in ('worm','cap')}
h=np.arange(-5.75,5.8,.5); I={}
for s in (-1,1):
    X=(C+s*2.25*m)[:,None]+h[None,:,None]*u[:,None]; I[s]={k:inside(M[k],X.reshape(-1,3)).reshape(X.shape[:2]) for k in M}
Ee={sg:{k:inside(M[k],C+sg*6.35*u) for k in M} for sg in (-1,1)}
h=np.arange(-5.75,5.8,.5)
for s in np.arange(0,S[-1]+.1,3.):
    j=np.abs(S-s).argmin(); o=[]
    for sg in (-1,1):
        w=['worm' if I[sg]['worm'][j,q] else 'cap' if I[sg]['cap'][j,q] else '' for q in range(len(h))]; g=[bool(x) for x in w]; k=0
        while k<len(g) and g[k]: k+=1
        o.append((k*.5,sum(g)*.5,'/'.join(sorted(set(w)-{''}))))
    e=['worm' if Ee[sg]['worm'][j] else 'cap' if Ee[sg]['cap'][j] else '' for sg in (-1,1)]
    print(nm,'s %.0f phi %.0f r %.1f'%(S[j],np.degrees(f[j]),r[j]),'worm side: from inner end %.1f, total %.1f (%s)'%o[0],'| cap side: %.1f, %.1f (%s)'%o[1],'| inner end wall',e[0] or '-','outer',e[1] or '-')
