import sys; sys.path.insert(0,'./work/s320')
from worm import *
g=load('./work/groove.brep')
def body(hx,sh=25.4,L=128.):
    f=lambda x:200-np.sqrt(142.1**2-x*x); pts=[(-L,0,0),(-L,sh,0),(-hx,sh,0),(-hx,f(hx),0),(hx,f(hx),0),(hx,sh,0),(L,sh,0),(L,0,0)]; return revolve(pts,AX,{3:(0,200-142.1,0)})
W=boole(BRepAlgoAPI_Cut,body(50.),[g,moved(g,HALF)]); S=solids(W); print([(valid(s),props(s)) for s in S]); save(max(S,key=props),'./work/worm50.brep')
