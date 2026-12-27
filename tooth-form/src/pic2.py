from pic1 import *; from final import *
def rows(f,gam,Mm,step,half=False):
    out=[]; n=int((f.hi-f.lo)*f.i/step)
    for a_ in range(n+1):
        q=f.lo+a_*step/f.i; Rm=Ro.from_rotvec(-f.e*(f.i*(q-gam))).as_matrix(); p=Mm@(Rm@(Wh(q)@f.C-f.O)); u=Mm@(Rm@(Wh(q)@f.u)); out.append((p,u))
    A=out+[(p*[1,-1,-1],u*[1,-1,-1]) for p,u in out]; B=[(p*[-1,1,-1],u*[-1,1,-1]) for p,u in A]; return A,B
class L: pass
def light(a,r2,i,gdeg,b,t0,lo,hi,z0):
    f=L(); d_=np.radians; f.i=i; f.g=d_(gdeg); f.lo,f.hi=d_(lo),d_(hi); f.e=np.array([np.cos(f.g),0,np.sin(f.g)]); f.O=np.array([0,a,0.]); f.C,f.u=pinline(a,r2,i,f.g,d_(b),d_(t0),z0); return f
fn=light(P['a'],P['r2'],P['i'],P['gdeg'],P['b'],P['t0'],P['lo'],P['hi'],P['z0']); fo=light(200.,148.,20,0.,16.,.1,-15.,15.,0.)
A2,B2=rows(fn,np.radians(-1.8412),M,st2); A1,B1=rows(fo,np.radians(-2.17),np.eye(3),st)
print('rollers on raceways: present',len(A1),len(B1),'new',len(A2),len(B2))
if __name__=="__main__":
    OR,BL=(.93,.45,.2),(.18,.5,.86)
    def rr(A,B,T): return [(cyl(p,u),c,1,T) for S_,c in((A,OR),(B,BL)) for p,u in S_]
    v=dict(up=(0,1,0),size=(1500,1300)); f=(0,-95,0)
    render([(W,bl,1,TW),(w,gr,1,Tw)]+rr(A1,B1,Tw),'out/b1.png',(260,110,420),f,scale=205,**v); render([(W2,bl,1,TW2),(w2,gr,1,Tw2)]+rr(A2,B2,Tw2),'out/b2.png',(260,110,420),f,scale=205,**v)
    cam=dict(up=(0,0,1),size=(1500,1000)); render([(W2,bl,1,TW2)]+R2,'out/a2.png',(85,410,130),(75,-70,0),scale=58,**cam); render([(W,bl,1,TW)]+R,'out/a1.png',(0,420,130),(0,-55,0),scale=58,**cam)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; [fm.fontManager.addfont('/usr/share/fonts/truetype/nanum/'+x_) for x_ in('NanumGothic.ttf','NanumGothicBold.ttf')]; plt.rcParams['font.family']='NanumGothic'
    fig=plt.figure(figsize=(16,12.2)); im=plt.imread
    def put(f_,box,t=None): a=fig.add_axes(box); g_=im(f_); a.imshow(g_[:int(len(g_)*.8)] if 'a' in f_[4:6] else g_[int(len(g_)*.0):]); a.axis('off'); return a
    fig.text(.02,.968,'한 방향 하중을 실제로 받는 롤러 비교 (휠 Ø320, 축 사이 200 mm, 20:1, 같은 4 × 11.8 롤러)',fontsize=19,weight='bold')
    for k_,(ti,c) in enumerate((('지금 모양: 이와 마주한 33개 중 5개',.02),('새 모양: 이와 마주한 17개 중 13개',.51))): fig.text(c,.925,ti,fontsize=17,weight='bold')
    put('out/a1.png',[.02,.565,.47,.345]); put('out/a2.png',[.51,.565,.47,.345])
    fig.text(.02,.54,'웜을 빼고 웜 쪽에서 본 그림. 붉을수록 힘을 많이 받고, 회색은 닿지 않아 놀고 있는 롤러.',fontsize=13.5)
    put('out/b1.png',[.02,.045,.47,.48]); put('out/b2.png',[.51,.045,.47,.48])
    fig.text(.02,.02,'주황: 한 방향 하중을 받는 줄, 파랑: 반대 방향. 새 모양은 웜 양 끝의 바깥쪽을 보는 면만 쓰고 웜 축을 3.4° 기울였다. 계산 결과이며 만들지 않았다. 회수로는 아직 없다.',fontsize=12.5)
    fig.savefig('out/compare.png',dpi=110)
