"""Short film of the grinder moving at 20:1. python animation.py [test]; writes ../연삭기_움직임.mp4"""
import subprocess, multiprocessing as mp, shutil
from pictures import *
FPS=24; Z=(1280,566); D="/tmp/w/frames"; ez=lambda t: t*t*(3-2*t); lerp=lambda a,b,t: a+(b-a)*t
SEG=[("all",7.5,"웜을 돌리면 회전판도 함께 돌아요.\n웜이 20바퀴 돌 때 회전판은 1바퀴예요."),
 ("worm",8.,"롤러 자리에 넣은 숫돌이 웜의 홈을 갈아요.\n노란 곳이 숫돌이 지나간 자리예요."),
 ("rock1",6.,"이번에는 휠을 올리고, 웜 자리에서 숫돌을 까딱 움직여요.\n그러면 휠의 이 옆면이 갈려요."),
 ("step",5.,"숫돌을 이 밖으로 빼고 휠을 살짝 들어 한 칸 돌려요.\n한 칸이 이 하나예요."),
 ("rock2",4.5,"다시 숫돌을 까딱 움직여 다음 이를 갈아요.\n이렇게 40번 되풀이해요.")]
AL=(-50.,41.)
def wheel_pose(kind,t):
    if kind=="rock1": return lerp(*AL,ez(min(t/.92,1))),0,0.,0.
    if kind=="rock2": return lerp(*AL,ez(min(t/.85,1))),1,0.,0.
    if t<.35: return lerp(AL[1],AL[0],ez(t/.35)),0,0.,0.
    u=(t-.35)/.65; l=8*ez(min(u/.25,1)) if u<.75 else 8*(1-ez(min((u-.75)/.2,1))); return AL[0],1,l,-9*(1-ez(min(max((u-.27)/.46,0),1)))
def make(kind):
    if kind=="all": s=Scene("worm",size=Z); cords(s); s.cam((820,-1000,760),(25,40,-100),262)
    elif kind=="worm": s=Scene("worm",size=Z,hide=("W1","W2")); s.cam((-150,-420,560),(8,168,6),98)
    else:
        s=Scene("wheel",size=Z,hide=("W1","W2")); s.cam((640,-430,560),(45,140,4),138)
        s.z=Scene("wheel",size=(330,330),hide=("W1","W2")); s.z.cam((95,55,420),(30,156,6),27,up=(0,1,0)); s.mask=Image.new("L",(1320,1320),0); ImageDraw.Draw(s.mask).ellipse((8,8,1311,1311),fill=255); s.mask=s.mask.resize((330,330),Image.LANCZOS)
    return s
def frame(s,kind,t):
    if kind in("all","worm"):
        ps=lerp(-15-DEL,15-DEL,ez(min(max((t-.04)/.88,0),1))); s.drop("band"); s.put("band","base",*band(ps),GREEN,False,flat=False); s.drop("race0")
        if ps+DEL>-14.4: add_race(s,-15,ps+DEL)
        s.pose(pose(ps)); return s.shot(),"웜 %.1f바퀴    회전판 %.0f도"%(20*(ps+15+DEL)/360,ps+15+DEL)
    al,tooth,lift,extra=wheel_pose(kind,t); done=2+tooth+(kind=="step" and tooth==0); rock=kind[:4]=="rock"
    for q in ([s,s.z] if rock else [s]):
        q.drop("band"); q.put("band","base",*band((al+PLACES[0][1])/20),GREEN,False)
        for m in range(4): q.drop("fl%d"%m)
        for m in range(done): V,F=flank(); M=rot(2,9*m)[:3,:3]; q.put("fl%d"%m,"top",V@M.T,F,GOLD,False,flat=True)
        q.drop("cur")
        if rock and al>-38: V,F=flank(99,-52*np.sin(np.radians(al))); M=rot(2,9*(2+tooth))[:3,:3]; q.put("cur","top",V@M.T,F,GOLD,False,flat=True)
        p=pose_wheel(al,0,2+tooth,lift,extra); q.pose({**p,"spin":p["fast"]@spindle_tf(0,s.holes)})
    img=s.shot()
    if rock:
        o=(930,222); img.paste(s.z.shot(),o,s.mask); d=ImageDraw.Draw(img); d.ellipse((o[0]+1,o[1]+1,o[0]+328,o[1]+328),outline="#16202c",width=4); q=s.px((30,156,10)); d.ellipse((q[0]-30,q[1]-30,q[0]+30,q[1]+30),outline="#16202c",width=3); a=np.array([o[0]+165,o[1]+165.]); b=np.array(q); v=(a-b)/np.linalg.norm(a-b); d.line((*(b+v*30),*(a-v*163)),fill="#16202c",width=3)
    return img,""
def card(img,cap,count):
    C=Image.new("RGB",(1280,720),"white"); C.paste(img,(0,120)); d=ImageDraw.Draw(C); d.multiline_text((640,56),cap,font=f(32),fill="#16202c",anchor="mm",align="center",spacing=10)
    if count: d.rounded_rectangle((870,620,1256,672),12,fill="#eef3f9"); d.text((1063,646),count,font=f(25),fill="#1d4f91",anchor="mm")
    d.text((1262,703),"임시 모양이에요. 실제로는 조금씩 여러 번 오가며 갈아요.",font=f(17,"R"),fill="#6b7480",anchor="rm"); return C
def job(a):
    lst=a; cur=None
    for n,kind,t,cap in lst:
        g=kind if kind in("all","worm") else "wheel"
        if g!=cur: s=make(kind); cur=g
        img,c=frame(s,kind,t); card(img,cap,c).save("%s/%04d.png"%(D,n),compress_level=1)
if __name__=="__main__":
    shutil.rmtree(D,ignore_errors=True) if D=="/tmp/w/frames" else None; os.makedirs(D); L=[]; n=0
    for kind,T,cap in SEG:
        N=int(T*FPS)
        for i in range(N): L.append((n,kind,i/(N-1),cap)); n+=1
    if "test" in sys.argv: L=[L[int(i)] for i in np.linspace(60,len(L)-10,9)]; job(L); sys.exit()
    k=4; q=len(L)//k+1; P=[mp.get_context("spawn").Process(target=job,args=(L[i*q:(i+1)*q],)) for i in range(k)]; [p.start() for p in P]; [p.join() for p in P]
    subprocess.run(["ffmpeg","-y","-loglevel","error","-framerate",str(FPS),"-i",D+"/%04d.png","-c:v","libx264","-crf","20","-pix_fmt","yuv420p","-movflags","+faststart",os.path.join(H,"..","연삭기_움직임.mp4")],check=True); print(len(L),"frames")
