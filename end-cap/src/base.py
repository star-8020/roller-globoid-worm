import sys; sys.path.insert(0,'./work/s320')
import worm; from worm import *
worm.SH=25.4
t0=time.time(); g=groove(); print('groove',valid(g),round(time.time()-t0),flush=True)
core=arcbody(FLOOR,75.); g=max(solids(boole(BRepAlgoAPI_Cut,g,core)),key=props); save(g,'./work/groove.brep'); print('trim',valid(g),round(time.time()-t0),flush=True)
def body(hx,sh=25.4,L=128.):
    f=lambda x:200-np.sqrt(142.1**2-x*x); pts=[(-L,0,0),(-L,sh,0),(-hx,sh,0),(-hx,f(hx),0),(hx,f(hx),0),(hx,sh,0),(L,sh,0),(L,0,0)]; return revolve(pts,AX,{3:(0,200-142.1,0)})
W=boole(BRepAlgoAPI_Cut,body(46.),[g,moved(g,HALF)]); S=solids(W); print(len(S),[valid(s) for s in S],[props(s)/1e3 for s in S],round(time.time()-t0)); save(S[0],'./work/worm0.brep')
