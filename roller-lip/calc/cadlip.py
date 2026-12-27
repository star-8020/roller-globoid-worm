"""Independent check on solids (OCCT): worm with ridge and slots, cut from the same surfaces as step-320, one shortened wheel tooth.
python3 cadlip.py worm|wheel builds; then rollers are put in by hand poses and volumes in common are measured."""
import os,sys
from geom import *
import worm as W
from worm import *
from loop import ROOT
L,Y0,H_,C_,E_,BOT=13.8,1.,2.0,.05,.02,.2
YRIDGE=Y0+L/2-CH-H_; FR=float(F_of(YRIDGE,C_))+.04      # exact radius is .04 above the formula
YSL=YRIDGE-.2                                          # raceway ground down to here (8 mm pin stops .2 above the ridge)
def fill(P0,P1,n=5):
    w=np.linspace(0,1,n)[None,:,None]; return P0[:,None]*(1-w)+P1[:,None]*w
def slot(nm,ya=None,yb=None,e=E_):
    """void behind the ridge; ya..yb along the roller, e set-back of the outer wall"""
    ya=YSL-.02 if ya is None else ya; yb=Y0+L/2+BOT if yb is None else yb; qa=np.radians(np.linspace(-15.,15.,301)); Y=np.linspace(ya,yb,3); Qm,Ym=np.meshgrid(qa,Y,indexing='ij')
    X,n,u,t=row(Qm,Ym); s=1 if nm=='A' else -1; pre=0 if nm=='A' else PRE
    o=rx(X+n*(D/2+e+pre),-i*Qm+i*GAM); r_=rx(X-n*(D/2+C_-pre*0),-i*Qm+i*GAM)
    if s<0: o,r_=o*FL,r_*FL
    # widen the slot tool a little above the ridge level only on the middle side: it ends inside the open groove
    walls=[o,fill(o[:,-1],r_[:,-1]),r_[:,::-1],fill(r_[:,0],o[:,0])]
    return tube(walls,cuts=[75,150,225])
def build_worm():                                      # a wedge beside the ridge top that the 8 mm pin clears is left in: on the safe side for the mesh check
    import time; t0=time.time(); g=groove(); core=arcbody(FR,75.); g=max(solids(boole(BRepAlgoAPI_Cut,g,core)),key=props); print('groove',valid(g),round(time.time()-t0,1),flush=True)
    S=[slot(k) for k in 'AB']; print('slots',[ (valid(x),round(props(x),1)) for x in S],round(time.time()-t0,1),flush=True)
    B=boole(BRepAlgoAPI_Cut,arcbody(142.1,XB),[g]+S+[moved(x,HALF) for x in [g]+S]); s=solids(B); print('worm',len(s),[valid(x) for x in s],[round(props(x)) for x in s],round(time.time()-t0,1)); save(s[0],'cad/worm.brep')
def build_wheel():
    import wheel as Wh
    z=np.linspace(0,28,57); rt=tip(FR,.4,z); rt=np.minimum(rt,170); core=Wh.blank(ROOT,False); g=Wh.gap_tool(); g=max(solids(boole(BRepAlgoAPI_Cut,g,core)),key=props)
    zz=np.r_[-z[:0:-1],z]; rr=np.r_[rt[:0:-1],rt]; k=np.abs(zz)<=28*np.sin(0)+24.; pts=[(0,120,-24)]+[(0,float(r),float(v)) for v,r in zip(zz[k],rr[k])]+[(0,120,24)]
    b=revolve(pts,Wh.AX); print('tip radius at z=0,10,21:',np.interp([0,10,21],z,rt).round(2))
    B=boole(BRepAlgoAPI_Cut,b,[moved(g,turn(Wh.AX,-np.radians(9*j))) for j in range(-3,3)])
    box=BRepPrimAPI_MakeBox(gp_Pnt(-62,120,-30),gp_Pnt(62,175,30)).Shape(); B=boole(BRepAlgoAPI_Common,B,box); s=solids(B); print('teeth block',[ (valid(x),round(props(x))) for x in s]); save(B,'cad/wheel.brep')
if __name__=='__main__': dict(worm=build_worm,wheel=build_wheel)[sys.argv[1]]()
