from ex import *; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
A,B,*_=getrows(); T=wt(0.); W=moved(load(OD+'wheel.brep'),T); Ti=T.Inverted()
for n,S in(('A',A),('B',B)):
    for i,(p,u) in enumerate(S):
        if p[1]>-20 or abs(p[2])>38: continue
        e=BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float,p-6*u)),gp_Pnt(*map(float,p+6*u))).Edge(); d=BRepExtrema_DistShapeShape(e,W); v=d.Value()
        if v<2.06:
            a=d.PointOnShape1(1); b=d.PointOnShape2(1).Transformed(Ti); s=(np.array([a.X(),a.Y(),a.Z()])-p)@u; print(n,i,round(v,3),'along roller %.1f'%s,'wheel r %.1f z %.1f'%(np.hypot(b.X(),b.Y()),b.Z()),'x %.0f'%p[0])
