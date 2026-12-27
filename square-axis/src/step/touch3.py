from ex import *; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
A,B,*_=getrows(); w=load(OD+'worm.brep'); W=moved(load(OD+'wheel.brep'),wt(0.)); D=P.get('D',4.); h=dict(J=4.2,K=6.0,L=6.0).get(N,6.6 if D>4.5 else 5.0)
ed=lambda p,u: BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float,p-h*u)),gp_Pnt(*map(float,p+h*u))).Edge()
S=[(p,u) for p,u in A if p[1]*(-1 if P['a']<100 else 1)<0 and np.hypot(p[0],p[1]+P['a'])<160 and abs(p[2])<27]; d=sorted(BRepExtrema_DistShapeShape(ed(p,u),W).Value() for p,u in S)
print(N,'rollers facing teeth',len(S),'axis to tooth, smallest (target >= %.1f)'%(D/2),np.round(d[:12],3),flush=True)
print(N,'axis to worm',np.round([BRepExtrema_DistShapeShape(ed(p,u),w).Value() for p,u in A[::len(A)//5]],3))
