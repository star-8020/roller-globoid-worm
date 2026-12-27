from pic import *; from cap import base,PHS,XT; from solids import *
SZ=(1500,1300)
# left: closed end, cap see-through. right: cut through one slot along the worm axis
DX=62.; a=shot([(W,WC,1,None),(C,CC,1,mat(tr(DX))),(SC,(.35,.35,.4),1,mat(tr(DX+44))),(SC,(.35,.35,.4),1,mat(tr(DX+44).Multiplied(HALF)))]+rol(),'f2a.png',(250,95,260),(48,-4,0),(0,1,0),98,SZ)
ph=np.radians(-PHS); er,ef=(v[0] for v in base(np.array([ph]))); r0=34.6
def cut(s):
    p=er*r0; ax=gp_Ax2(gp_Pnt(*map(float,p-60*ef-np.array([60,0,0]))),gp_Dir(*map(float,-er)),gp_Dir(1,0,0)); b=BRepPrimAPI_MakeBox(ax,170.,140.,90.).Shape(); 
    from OCP.Bnd import Bnd_Box; from OCP.BRepBndLib import BRepBndLib
    v=BRepPrimAPI_MakeBox(ax,170.,140.,90.); return boole(BRepAlgoAPI_Common,s,v.Shape())
def half(s):
    from OCP.gp import gp_Pln
    f=BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*map(float,er*r0)),gp_Dir(*map(float,er))),-300,300,-300,300).Face(); h=BRepPrimAPI_MakePrism(f,gp_Vec(*map(float,-er*200))).Shape(); return boole(BRepAlgoAPI_Common,s,h)
wc,cc=half(load(O+'worm.brep')),half(load(O+'cap.brep')); ww,cp=poly(wc),poly(cc,.04)
rr=[(poly(half(moved(roller(),place(x,v))),.01),BL if nm=='B' else OR,1,None) for nm,st,t,x,v in RL if nm=='B' and st==0 and x[0]>5 and abs(np.degrees(np.arctan2(-x[2],-x[1]))+PHS)<40 and np.hypot(x[1],x[2])<43]
q=er*r0+np.array([33.,0,0])+ef*6; b=shot([(ww,WC,1,None),(cp,CC,1,None)]+rr,'f2b.png',tuple(q+er*300),tuple(q),(1,0,0),30,SZ)
M=Image.new('RGB',(3000,1700),'white'); M.paste(Image.open('f2a.png'),(0,190)); M.paste(Image.open('f2b.png').crop((100,0,1500,1300)),(1580,190)); D=ImageDraw.Draw(M)
D.text((60,40),'캡을 덮으면 롤러 길이 닫혀요',font=F(64),fill=INK); D.text((60,125),'왼쪽: 캡을 떼어 놓은 모습     오른쪽: 회수 홈 하나를 따라 자른 단면',font=F(38,False),fill=(80,88,100))
A=lambda X:(lambda p:(p[0],p[1]+190))(a(X)); B=lambda X:(lambda p:(p[0]+1480,p[1]+190))(b(X))
pt=lambda nm,s,st=0:(lambda L,h:np.array([np.interp(s,L.s,L.CC[:,k]) for k in range(3)])*h)(LL[nm],np.array([1,-1,-1.]) if st else 1.)
def arrow(P,col=(200,20,60),w=11):
    P=[tuple(p) for p in P]; D.line(P,fill=col,width=w,joint='curve'); e=np.array(P[-1]); d=e-np.array(P[-4]); d/=np.linalg.norm(d); n=np.array([-d[1],d[0]]); D.polygon([tuple(e+d*30),tuple(e+n*24),tuple(e-n*24)],fill=col)
bs=567.6
sl=np.linspace(bs+38,bs+72,60); arrow([B(pt('B',s)*[1,0,0]+er*r0+ef*(pt('B',s)@ef)) for s in sl])
sp=lambda f,x:np.array([x,-34*np.cos(np.radians(f)),-34*np.sin(np.radians(f))])
label(D,'웜과 롤러',(80,300),A(np.array([-10,66,0]))); label(D,'캡\n(웜과 함께 돎)',(760,260),A(np.array([DX+48,45,18]))); label(D,'M5 나사 2개',(1130,1400),A(sp(297,DX+44+54))); label(D,'긴 목은 베어링까지 닿음\n베어링 너트가 캡도 눌러 줌',(250,1500),(1240,820))
c=lambda x,e: B(er*r0+np.array([x,0,0])+ef*e)
label(D,'캡',(2700,260),c(48.5,12)); label(D,'웜 (한 덩어리)',(2560,1300),c(20,14)); label(D,'곧은 회수 홈',(1640,1400),c(14,0)); label(D,'이음매: 롤러가 곧게\n가는 자리라 걸리지 않게\n모서리를 0.2 mm 깎음',(1600,900),c(XT,-2.2)); label(D,'롤러와 벽 틈\n한쪽 0.1 mm',(2640,640),c(40.5,9))
M.save('그림2.png'); M.resize((1500,850)).save('p2s.png')
