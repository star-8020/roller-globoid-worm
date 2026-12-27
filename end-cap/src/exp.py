import sys; sys.path.insert(0,'./work/s320')
import export as X
from export import *
from circ import Loop
from cap import FLIP, HALF, XPL, cyl_x, SHOLE
O='./work/out/'; W=TopoDS.Solid_s(solids(load(O+'worm.brep'))[0]); C=TopoDS.Solid_s(solids(load(O+'cap.brep'))[0]); D_='./work/deliver/step/'; os.makedirs(D_,exist_ok=True)
def screw():
    a=cyl_x(33.5,51.,2.5,*SHOLE); b=cyl_x(51.,56.,4.25,*SHOLE); return solids(boole(BRepAlgoAPI_Fuse,a,b))[0]
if __name__=="__main__":
    for s,n,c in ((W,'worm320 end-cap type','worm'),(C,'end cap (2 pieces, same part)','cap')): d=Doc(n); d.part(s,n,COL[c]); f=D_+('worm-320_end-cap-type.step' if c=='worm' else 'end-cap.step'); d.write(f); report(f)
    d=Doc('asm'); A=d.asm('roller worm 320 with end caps'); d.put(A,d.part(W,'worm (1 piece)',COL['worm']),'worm'); l=d.part(C,'end cap',COL['cap']); d.put(A,l,'end cap +'); d.put(A,l,'end cap -',FLIP); ro=roller()
    sc=d.part(screw(),'M5 screw (simple shape)',(.35,.35,.38)); 
    for k,t in enumerate((None,HALF,FLIP,FLIP.Multiplied(HALF))): d.put(A,sc,f'screw {k+1}',t)
    for nm in 'AB':
        l=d.part(ro,f'needle roller 4x11.8 row {nm}',COL[nm]); L=Loop(nm,.1); P,u,_,_=L.rollers(0.)
        for st in (0,1):
            g=d.asm(f'loop {nm}{st+1}'); h=np.array([1,-1,-1.]) if st else 1.; [d.put(g,l,f'{nm}{st+1}-{k+1}',place(x*h,v*h)) for k,(x,v) in enumerate(zip(P,u))]; d.put(A,g,f'loop {nm}{st+1}')
    f=D_+'assembly-320_end-cap-type.step'; d.write(f); report(f)
