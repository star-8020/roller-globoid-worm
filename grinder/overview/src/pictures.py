"""Five pictures, one idea each. python pictures.py [numbers]"""
from render import *
from PIL import ImageDraw, ImageFont
FT="/usr/share/fonts/truetype/nanum/NanumSquareRound%s.ttf"; f=lambda n,b="B":ImageFont.truetype(FT%b,n); W,HH=1800,1240; RED=(.88,.12,.16)
def frame_pic(img,no,head,labels,out,note="지금의 320 mm 웜과 휠로 그린 임시 모양이에요. 치형이 정해지면 바뀔 수 있어요."):
    C=Image.new("RGB",(W,HH+200),"white"); C.paste(img,(0,170)); d=ImageDraw.Draw(C); d.rounded_rectangle((40,34,128,122),20,fill="#1d4f91"); d.text((84,78),str(no),font=f(56),fill="white",anchor="mm"); y=78
    lines=head.split("\n"); [d.text((156,y+(i-(len(lines)-1)/2)*52),l,font=f(43),fill="#16202c",anchor="lm") for i,l in enumerate(lines)]
    for t,p,q in labels:
        p=(p[0],p[1]+170); q=(q[0],q[1]+170); b=d.multiline_textbbox(q,t,font=f(36),anchor="mm",align="center",spacing=8); b=(b[0]-16,b[1]-11,b[2]+16,b[3]+11); e=(min(max(p[0],b[0]),b[2]),min(max(p[1],b[1]),b[3]))
        d.line((*e,*p),fill="white",width=9); d.line((*e,*p),fill="#16202c",width=4); d.ellipse((p[0]-8,p[1]-8,p[0]+8,p[1]+8),fill="#16202c",outline="white",width=2); d.rounded_rectangle(b,12,fill="white",outline="#16202c",width=3); d.multiline_text(q,t,font=f(36),fill="#16202c",anchor="mm",align="center",spacing=8)
    d.text((W-30,HH+182),note,font=f(24,"R"),fill="#6b7480",anchor="rm"); C.save(out); return C
def out(n): return os.path.join(H,"..","그림%d.png"%n)
def cords(s):
    a=np.array([[145,20,-104],[145,-214,-104]]); s.tube("cord1",a,(.5,.36,.32),1.6,False); s.tube("cord2",[[145,-240,-115],[145,-240,-300]],(.5,.36,.32),1.6,False)
def add_race(s,x0,x1,c=GOLD,start=0): V,F=raceway(x0,x1); s.put("race%d"%start,"fast",V,F,c,False,flat=True)
def p1():
    s=Scene("worm"); s.put("band","base",*band(0),GREEN,False,flat=True); cords(s); add_race(s,-15,DEL); s.pose({**pose(0)}); s.cam((820,-1000,760),(40,40,-150),325)
    s.tube("a1",arcpts((172,200,0),(1,0,0),52,-60,150,(0,0,1)),RED,4); s.tube("a2",arcpts((0,0,-44),(0,0,1),118,-100,-190,(1,0,0)),RED,4); s.pose(pose(0)); img=s.shot()
    L=[("웜\n(갈 부품)",s.px((30,200,60)),(1330,120)),("숫돌",s.px(s.Pw-s.u*12),(800,60)),("회전판",s.px((-120,-60,-52)),(230,560)),("20:1로 묶는\n기어와 강철 띠",s.px((-130,120,-60)),(300,150)),("팽팽하게\n당기는 추",s.px((145,-240,-320)),(1040,1120))]
    return frame_pic(img,1,"웜을 돌리면 회전판도 함께 돌아요. 웜이 20바퀴 돌 때\n회전판은 1바퀴, 실제로 맞물려 도는 비율 그대로예요.",L,out(1))
def p2():
    s=Scene("worm",hide=("W1","W2")); ps=4.; s.put("band","base",*band(ps),GREEN,False); add_race(s,-15,ps+DEL); s.pose(pose(ps)); s.cam((-150,-420,560),(8,168,-2),97)
    s.tube("a1",arcpts((74,200,0),(1,0,0),58,-100,75,(0,0,1)),RED,2.6); s.tube("a2",arcpts((0,0,20),(0,0,1),88,108,70,(1,0,0)),RED,2.6); s.pose(pose(ps)); img=s.shot(); T=s.p["top"]; tip=(T@np.r_[s.Pw-s.u*10,1])[:3]
    V,_=raceway(-9,-8.5); g=V.mean(0)
    L=[("웜",s.px((-20,212,56)),(420,130)),("갈린 자리",s.px(g,"fast"),(230,560)),("숫돌\n(롤러 자리)",s.px(tip),(1330,700)),("회전판과 함께\n천천히 돈다",s.px((T@np.r_[s.Pw-s.u*70,1])[:3]+[0,0,14]),(1390,1040))]
    return frame_pic(img,2,"롤러가 있을 자리에 숫돌을 넣었어요. 웜이 돌고 회전판이 따라 돌면,\n숫돌이 지나간 자리가 그대로 롤러가 구를 홈이 돼요.",L,out(2))
def p3():
    s=Scene("worm",size=(890,1240),hide=("W1","W2","C1","09_plate_right")); s.put("band","base",*band(0),GREEN,False); add_race(s,-15,15); V,F=raceway(); s.put("r2","fast",(V-[0,200,0])*[1,-1,-1]+[0,200,0],F,(1.,.93,.70),False,flat=True); q=pose(-DEL,9.,16.); s.pose(q); s.cam((250,-820,640),(10,60,-40),205)
    s.tube("a1",arcpts((0,0,-20),(0,0,1),165,-60,-105,(1,0,0)),RED,4.5); s.tube("a0",[[158,-75,-112],[158,-75,-52]],RED,4.5); s.pose(q); A_=s.shot(); la=[("볼 덕분에\n정확히 한 칸씩",s.px((RP*np.cos(-1.9),RP*np.sin(-1.9),-88)),(300,1130)),("둘째 홈",s.px((V[len(V)//3]-[0,200,0])*[1,-1,-1]+[0,200,0],"fast"),(690,120))]
    s=Scene("worm",size=(890,1240),hide=("W1","W2","C1","09_plate_right")); s.put("band","base",*band(0),GREEN,False); add_race(s,-15,15); m=pose(-DEL); lift=np.eye(4); lift[2,3]=125; m["worm"]=lift@rot(2,40,(0,200,0)); 
    for k in("worm","race0"): s.A[k]=("worm",s.A[k][1])
    s.pose(m); s.cam((250,-820,640),(10,90,20),215); s.tube("a1",arcpts((0,200,215),(0,0,1),92,-150,20,(1,0,0)),RED,4.5); s.pose(m); B_=s.shot(); lb=[("웜",s.px((-60,200,30),"worm"),(180,190))]
    img=Image.new("RGB",(W,HH),"white"); img.paste(A_,(0,0)); img.paste(B_,(910,0)); d=ImageDraw.Draw(img); d.line((900,40,900,1200),fill="#c8ced6",width=4)
    return frame_pic(img,3,"왼쪽: 회전판 윗부분을 한 칸 돌리면 둘째 홈을 갈아요.\n오른쪽: 웜을 좌우로 바꿔 끼우면 홈의 반대쪽 벽을 갈아요.",la+[(t,(p[0]+910,p[1]),(q[0]+910,q[1])) for t,p,q in lb],out(3))
def wheel_scene(al,k=0,tooth=0,lift=0.,extra=0.,size=(W,HH),hide=(),done=0,ztop=None):
    s=Scene("wheel",size=size,hide=("W1","W2")+tuple(hide)); p=pose_wheel(al,k,tooth,lift,extra); ps=(al+PLACES[k][1])/20; s.put("band","base",*band(ps),GREEN,False)
    for m in range(done): V,F=flank(); M=rot(2,9*m)[:3,:3]; s.put("fl%d"%m,"top",V@M.T,F,GOLD,False,flat=True)
    if ztop is not None: V,F=flank(99,ztop); M=rot(2,9*tooth)[:3,:3]; s.put("cur","top",V@M.T,F,GOLD,False,flat=True)
    p={**p,"spin":p["fast"]@spindle_tf(k,s.holes)}; s.pose(p); return s,p
def p4():
    al=-8.; s,p=wheel_scene(al,tooth=3,done=3,ztop=-52*np.sin(np.radians(al))); s.cam((640,-430,560),(20,165,-12),178); c=(38,200,0)
    for i,g in enumerate((-32,32)):
        for k in("SR_body","SR_nose","SR_pin","SR_cable"): _,v,f_=s.M[k]; s.put("gh%d%s"%(i,k),"gh%d"%i,v,f_,(.62,.66,.72),False,op=.28); p["gh%d"%i]=pose_wheel(g,0)["fast"]
    s.tube("a1",arcpts(c,(1,0,0),188,2,27,(0,1,0)),RED,4.4); s.tube("a3",arcpts(c,(1,0,0),188,-2,-27,(0,1,0)),RED,4.4); s.pose(p); img=s.shot(); C,u=s.holes[0]
    P=[("휠\n(갈 부품)",(420,1030),(190,1130)),("웜 자리에 끼운\n숫돌 잡는 막대",s.px((-30,190,30)),(400,110)),("숫돌 자리를 옮기는\n구멍 3개",s.px((9.7,200+31*np.cos(np.radians(105)),31*np.sin(np.radians(105))),"fast"),(860,60))]
    z,p=wheel_scene(al,tooth=3,done=3,ztop=-52*np.sin(np.radians(al)),size=(720,720)); z.cam((95,55,420),(30,156,6),27,up=(0,1,0)); z.pose(p); ins=z.shot(); m=Image.new("L",(2160,2160),0); ImageDraw.Draw(m).ellipse((12,12,2147,2147),fill=255); m=m.resize((720,720),Image.LANCZOS); o=(1050,500); img.paste(ins,o,m); d=ImageDraw.Draw(img); d.ellipse((o[0]+3,o[1]+3,o[0]+716,o[1]+716),outline="#16202c",width=6); q=s.px(C-u*2,"spin"); d.ellipse((q[0]-46,q[1]-46,q[0]+46,q[1]+46),outline="#16202c",width=5)
    a=np.array([o[0]+360,o[1]+360.]); b=np.array(q); t=(a-b)/np.linalg.norm(a-b); d.line((*(b+t*46),*(a-t*357)),fill="#16202c",width=5)
    e=z.px(C+u*1,"spin"); g=z.px((rot(2,9)[:3,:3]@np.array([2.6,152,28.]))[:3],"top"); P+=[("숫돌",(o[0]+e[0],o[1]+e[1]),(o[0]+190,o[1]+110)),("갈린 자리",(1484,900),(1240,1110))]
    return frame_pic(img,4,"이번에는 자리를 바꿔요. 휠을 회전판에 올리고, 웜 자리에서 숫돌을\n까딱까딱 움직이면 이의 옆면이 갈려요.",P,out(4))
def p5():
    s,p=wheel_scene(-50.,tooth=4,lift=8.,extra=-4.5,done=4); s.cam((470,-700,600),(25,75,-20),200); s.tube("a0",[[-182,-40,-95],[-182,-40,-35]],RED,5); s.tube("a1",arcpts((0,0,52),(0,0,1),118,-40,-125,(1,0,0)),RED,5); s.pose(p); img=s.shot()
    L=[("다 간 이",s.px((rot(2,9)[:3,:3]@np.array([3.8,150,18.])),"top"),(1480,620)),("한 칸 = 이 하나",s.px((0,-118,52)),(330,380)),("볼 40개가\n칸을 정확히 잡는다",s.px((RP*np.cos(-1.35),RP*np.sin(-1.35),-90)),(1010,1130)),("숫돌은 이 밖으로\n비켜 있다",s.px(s.holes[0][0]-0*s.holes[0][1],"spin"),(960,70))]
    return frame_pic(img,5,"이 하나를 갈고 나면 회전판 윗부분을 살짝 들어 한 칸 돌려요.\n40번 되풀이하고, 휠을 뒤집어 반대쪽 옆면도 똑같이 갈아요.",L,out(5))
if __name__=="__main__":
    for n in (sys.argv[1:] or "12345"): globals()["p"+n](); print("picture",n)
