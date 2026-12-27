from ex import *; from hand import roller,place
A,B,*_=getrows(); w=load(OD+'worm.brep'); ro=roller(); out=[]
for S in(A,B):
    for i in range(3,len(S),max(1,len(S)//14)): out.append(round(sum(props(s) for s in solids(boole(BRepAlgoAPI_Common,moved(ro,place(*S[i])),w,par=False))),3))
print(N,len(A),len(B),'roller in worm mm3',out)
