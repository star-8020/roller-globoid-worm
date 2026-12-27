import sys; sys.path.insert(0,'./work/s320')
from view import *; from parts import roller, place
from circ import Loop; from cap import FLIP,HALF,ring,cyl_x,loadturn
from exp import screw
from PIL import Image, ImageDraw, ImageFont
O='./work/out/'; WC,CC,OR,BL=(.80,.84,.88),(.93,.80,.52),(.95,.45,.19),(.15,.49,.88)
def shot(items,f,pos,focal,up,scale,size):
    """like render, plus a function that turns 3-D points into pixels"""
    render(items,f,pos,focal,up=up,scale=scale,size=size)
    p,q,u=(np.array(v,float) for v in (pos,focal,up)); d=(q-p)/np.linalg.norm(q-p); r=np.cross(d,u); r/=np.linalg.norm(r); v=np.cross(r,d); k=size[1]/2/scale
    return lambda X:(size[0]/2+k*float((np.array(X)-q)@r),size[1]/2-k*float((np.array(X)-q)@v))
def F(n,b=True): return ImageFont.truetype('/usr/share/fonts/truetype/nanum/NanumSquareRound%s.ttf'%('B' if b else 'R'),n)
INK=(28,34,44)
def label(D,txt,at,to,n=34,col=INK):
    b=D.multiline_textbbox((0,0),txt,font=F(n),spacing=8); w,h=b[2]-b[0],b[3]-b[1]; x,y=at; bx=(x-14,y-10,x+w+14,y+h+18)
    if to is not None:
        cx=min(max(to[0],bx[0]),bx[2]); cy=min(max(to[1],bx[1]),bx[3]); D.line((cx,cy,*to),fill=col,width=4); D.ellipse((to[0]-8,to[1]-8,to[0]+8,to[1]+8),fill=col,outline='white',width=2)
    D.rounded_rectangle(bx,12,fill='white',outline=col,width=3); D.multiline_text((x,y),txt,font=F(n),fill=col,spacing=8)
W=poly(load(O+'worm.brep')); C=poly(load(O+'cap.brep'),.05); RO=poly(roller()); SC=poly(screw())
LL={nm:Loop(nm,.1) for nm in 'AB'}; RL=[]
for nm in 'AB':
    P,u,t,g=LL[nm].rollers(0.)
    for st in (0,1):
        h=np.array([1,-1,-1.]) if st else np.ones(3); RL+=[(nm,st,int(tt),x*h,v*h) for x,v,tt in zip(P,u,t)]
def rol(sel=lambda *a:True,op=1.,shift=0.): return [(RO,OR if nm=='A' else BL,op,mat(place(x+np.array([shift,0,0]),v))) for nm,st,t,x,v in RL if sel(nm,st,t,x)]
def tr(x): t=gp_Trsf(); t.SetTranslation(gp_Vec(x,0,0)); return t
