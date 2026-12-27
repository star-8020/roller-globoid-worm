from pic import *
n={nm:[sum(1 for a,st,t,x,v in RL if a==nm and st==0 and t==k) for k in range(4)] for nm in 'AB'}; print(n)
SZ=(900,1150); V=((330,200,190),(0,0,0),(1,0,0),92,SZ); cm=(C,CC,1,mat(FLIP)); sm=[(SC,(.35,.35,.4),1,mat(FLIP)),(SC,(.35,.35,.4),1,mat(FLIP.Multiplied(HALF)))]; cp=[(C,CC,1,None),(SC,(.35,.35,.4),1,None),(SC,(.35,.35,.4),1,mat(HALF))]
S=[[(W,WC,1,None),cm]+sm,[(W,WC,1,None),cm]+sm+rol(lambda nm,st,t,x:t in (1,2,3)),[(W,WC,1,None),cm]+sm+cp+rol(lambda nm,st,t,x:t in (1,2,3)),[(W,WC,1,None),cm]+sm+cp+rol()]
T=[('1. 아래 캡 붙이기','웜을 세우고 캡을 나사로 붙여요.\n위에서 회수 홈 4곳에 롤러를\n30개씩 떨어뜨려요.'),('2. 윗면에 롤러 눕히기','끝면에 판 길 4곳에 12개씩\n그리스로 붙여 눕혀요.\n길이 파여 있어 흩어지지 않아요.'),('3. 위 캡 덮기','돌기를 길에 맞춰 내리고\n나사로 붙여요. 돌기가\n롤러 길의 뚜껑이 돼요.'),('4. 바깥 홈 채우기','회로마다 남은 120개를 옆에서\n그리스로 붙이고, 빠지지 않게\n덮개를 씌워요.')]
M=Image.new('RGB',(3600,1800),'white'); D=ImageDraw.Draw(M); D.text((60,36),'조립 순서',font=F(64),fill=INK); D.text((400,58),'롤러는 회로당 162개, 모두 648개 (4 × 11.8 mm)',font=F(38,False),fill=(80,88,100))
for k,(s,(t,d)) in enumerate(zip(S,T)):
    shot(s,f'f3{k}.png',*V); M.paste(Image.open(f'f3{k}.png'),(k*900,140)); D.text((k*900+60,1330),t,font=F(50),fill=INK); D.multiline_text((k*900+60,1420),d,font=F(40,False),fill=INK,spacing=16)
M.save('그림3.png'); M.resize((1500,750)).save('p3s.png')
