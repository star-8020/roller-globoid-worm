from bo import *
Z1=int(round(P['z2']/P['i'])); HX=max(abs(LO),HI)
def fillr(P0,P1,n=7):
    w=np.linspace(0,1,n)[None,:]; r0,r1=(np.hypot(P[...,1],P[...,2]) for P in(P0,P1)); f0,f1=(np.arctan2(P[...,2],-P[...,1]) for P in(P0,P1)); f1=f0+(f1-f0+np.pi)%(2*np.pi)-np.pi; r=r0[:,None]*(1-w)+r1[:,None]*w; f_=f0[:,None]*(1-w)+f1[:,None]*w
    return np.stack([P0[:,None,0]*(1-w)+P1[:,None,0]*w,-r*np.cos(f_),r*np.sin(f_)],-1)
def side(q):
    y=np.linspace(-LH-4,LH+2.8,10); out=[]
    for a_ in q:
        p,U,N=strip(a_,y); dq=max(abs(np.degrees(a_))-HX,0); out.append(p-N*(f.D/2+.25*sm(dq/1.6)))
    return np.array(out)
def wormE():
    t0=time.time(); G2=np.degrees(g.gam); q=np.radians(np.linspace(-HX-6,HX+6,151 if Z1>1 else 331))+g.gam; A=side(q); B=side(-q+2*g.gam)*np.array([-1,1,-1]); print('meridian check',np.abs(np.degrees(np.arctan2(A[...,2],-A[...,1])-np.arctan2(B[...,2],-B[...,1])+np.pi)%360-180).max().round(1))
    sld.UNI=True; G=tube([A,fillr(A[:,-1],B[:,-1]),B[:,::-1],fillr(B[:,0],A[:,0])],cuts=[25,50,75,100,125] if Z1>1 else list(range(30,320,30))); print('tool',valid(G),props(G)); Xe=XB1+4; xf=np.linspace(-Xe,Xe,61); core=spline_rev(np.stack([xf,floor(xf),0*xf],-1),AXW,[(Xe,0,0),(-Xe,0,0)]); G=max(solids(boole(BRepAlgoAPI_Cut,G,core)),key=props)
    xb=np.linspace(-XB1,XB1,61); body=spline_rev(np.stack([xb,tiprad(xb),0*xb],-1),AXW,[(XB1,0,0),(-XB1,0,0)]); W=boole(BRepAlgoAPI_Cut,body,[moved(G,turn(AXW,2*np.pi*k/Z1)) for k in range(Z1)]); S=solids(W); print('body',len(S),[round(props(s)/1e3,1) for s in S]); W=max(S,key=props)
    RC=float(tiprad(np.array(XB1-4.5))); W=boole(BRepAlgoAPI_Common,W,BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-150,0,0),gp_Dir(1,0,0)),RC,300.).Shape()); W=max(solids(W),key=props); print("clip r",RC)
    pb=np.unwrap(np.arctan2(B[:,5,2],-B[:,5,1])); xb_=B[:,5,0]; ang=pb[(xb_>XB1-3.6)&(xb_<XB1+7.)]; a0,a1=ang.min(),ang.max(); ri=float(floor(np.array(XB1-2.)))+.5; print('fin sector deg',np.degrees(a1-a0),'inner r',ri); cut=[]
    for k in range(Z1):
        w_=np.pi-a1+2*np.pi*k/Z1; ax=gp_Ax2(gp_Pnt(XB1-3.6,0,0),gp_Dir(1,0,0),gp_Dir(0,float(np.cos(w_)),float(np.sin(w_)))); c_=boole(BRepAlgoAPI_Cut,BRepPrimAPI_MakeCylinder(ax,120.,6.,float(a1-a0)).Shape(),BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(XB1-5,0,0),gp_Dir(1,0,0)),ri,12.).Shape()); cut+=[c_,moved(c_,turn(AXY,np.pi))]
    W=boole(BRepAlgoAPI_Cut,W,cut); S=solids(W); print('after fins',len(S),[round(props(x)) for x in S]); W=max(S,key=props)
    sh=revolve([(-XB1-45,0,0),(-XB1-45,SH,0),(XB1+45,SH,0),(XB1+45,0,0)],AXW); S=solids(boole(BRepAlgoAPI_Fuse,[W],[sh])); print('worm',len(S),[valid(s) for s in S],[round(props(s)/1e3,1) for s in S],round(time.time()-t0,1)); return max(S,key=props)
if __name__=="__main__": 
    pickle.dump(dict(gam=float(g.gam)),open(OD+'g.pkl','wb')); save(wormE(),OD+'worm.brep')
