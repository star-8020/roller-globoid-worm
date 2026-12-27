from pic import *
SZ=(1500,1300)
# worm end with the rollers lying in the pockets | cap seen from the worm side
a=shot([(W,WC,1,None)]+rol(),'f1a.png',(330,75,150),(18,0,6),(0,1,0),74,SZ)
b=shot([(C,CC,1,None)],'f1b.png',(-260,75,150),(52,0,-6),(0,1,0),74,SZ)
M=Image.new('RGB',(3000,1700),'white'); M.paste(Image.open('f1a.png'),(0,190)); M.paste(Image.open('f1b.png'),(1500,190)); D=ImageDraw.Draw(M)
D.text((60,40),'롤러가 도는 자리만 끝으로 뺐어요',font=F(64),fill=INK); D.text((60,125),'왼쪽: 캡을 뺀 웜 끝     오른쪽: 웜 쪽에서 본 캡 (양 끝에 같은 것 하나씩)',font=F(38,False),fill=(80,88,100))
A=lambda X:(lambda p:(p[0],p[1]+190))(a(X)); B=lambda X:(lambda p:(p[0]+1500,p[1]+190))(b(X))
pt=lambda nm,s,st=0:(lambda L,h:np.array([np.interp(s,L.s,L.CC[:,k]) for k in range(3)])*h)(LL[nm],np.array([1,-1,-1.]) if st else 1.)
import json
base_=567.6
label(D,'웜 끝면에 판 롤러 길\n(끝면 쪽으로 다 열려 있음)',(60,1480),A(pt('B',base_+32)))
label(D,'곧은 회수 홈으로 들어감',(1000,250),A(pt('B',base_+55,1)))
label(D,'하중을 받는 롤러 줄',(60,240),A(pt('B',base_-34,1)))
label(D,'끝면은 그대로 남아\n벽이 두꺼움',(1130,1430),A(np.array([46.,-41,-8])))
json.dump(1,open('/dev/null','w'))
from turn import cyl
def capP(nm,s,st=0): return pt(nm,s,st)+np.array([2.1,0,0])
label(D,'캡의 돌기 4개가\n롤러 길을 덮음',(2560,260),B(capP('A',base_+30,1)))
label(D,'끝이 혀처럼 나와\n롤러를 홈 쪽으로 돌림',(1560,1470),B(capP('B',base_+55,0)))
label(D,'나사 자리 2곳',(2620,1500),B(np.array([46,-34*np.cos(np.radians(297)),-34*np.sin(np.radians(297))])))
M.save('그림1.png'); M.resize((1500,850)).save('p1s.png')
