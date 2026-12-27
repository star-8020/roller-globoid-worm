from ex import *; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
A,B,*_=getrows(); w=load(OD+'worm.brep'); D=P.get('D',4.); h=dict(J=4.2,K=6.0,L=6.0)[N]; nz=len(A)//2; r=[]
for i in list(range(1,nz,2*(nz//40))):
    p,u=A[i]; e=BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float,p-h*u)),gp_Pnt(*map(float,p+h*u))).Edge(); d=BRepExtrema_DistShapeShape(e,w); a=d.PointOnShape1(1); b=d.PointOnShape2(1); r.append((i,round(d.Value(),3),round(p[0],1),round(np.hypot(p[1],p[2]),1),'worm pt x %.1f r %.1f | N x-comp %.2f'%(b.X(),np.hypot(b.Y(),b.Z()),b.X()-a.X())))
[print(*x) for x in r if abs(x[1]-D/2)>.004]; print(N,len(r),'checked')
