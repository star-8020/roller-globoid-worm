import store
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; import glob,pickle,numpy as np
[fm.fontManager.addfont(x) for x in glob.glob('/usr/share/fonts/truetype/nanum/NanumGothic*.ttf')]; plt.rcParams['font.family']='NanumGothic'; O=store.OUT+'/'; I='#191919'; S='#666666'; B='#257de0'; G='#b9c2cb'
P=[('L','L  나사 한 줄, 롤러 한 줄','웜 지름 113 × 109 mm · 5.6 kg · 회수로 2개'),('K','K  나사 두 줄, 롤러 한 줄 (추천)','웜 지름 136 × 108 mm · 8.2 kg · 회수로 4개'),('J','J  나사 두 줄, 롤러 두 줄','웜 지름 142 × 106 mm · 8.4 kg · 회수로 8개'),('F','F  나사 세 줄, 롤러 한 줄, 굵은 웜','웜 지름 201 × 114 mm · 21 kg · 회수로 6개'),('G','G  나사 세 줄, 롤러 두 줄, 굵은 웜','웜 지름 204 × 114 mm · 19 kg · 회수로 12개')]
fig=plt.figure(figsize=(20,13),facecolor='white'); fig.text(.02,.953,'작은 웜 세 안과 굵은 웜 두 안 (모두 직각 축, 같은 축척)',fontsize=26,weight='bold',color=I)
for k,(n,t,a) in enumerate(P):
    c,r=k%3,k//3; x,y=.012+c*.33,.5-r*.475; im=plt.imread(store.OUT+f'/c_{n}.png')[60:960,300:1260]; ax=fig.add_axes([x,y+.07,.31,.375]); ax.imshow(im); ax.axis('off'); fig.text(x+.012,y+.042,t,fontsize=19.5,weight='bold',color=I); fig.text(x+.012,y+.012,a,fontsize=16,color=S)
q=[('함께 힘을 받는 롤러 (개)',[7,9,17,9,23],'{:.0f}'),('토크, 가장 약한 때 (N·m)',[1080,1350,1470,1870,2700],'{:,.0f}'),('비틀림에 버티는 정도\n(N·m/초각)',[119,139,117,130,87],'{:.0f}'),('최고 속도 (rpm)',[20,31,31,34,30],'{:.0f}')]
for k,(t,v,f) in enumerate(q):
    c,r=k%2,k//2; X,Y=.695+c*.155,.305-r*.215; ax=fig.add_axes([X,Y,.105,.125]); ax.barh(range(5),v,color=[G,B,G,G,G],height=.62); ax.invert_yaxis(); ax.set_xlim(0,max(v)*1.12); ax.set_yticks(range(5),['L','K','J','F','G'],fontsize=15,color=I); ax.set_xticks([]); [s.set_visible(False) for s in ax.spines.values()]; ax.tick_params(length=0); [ax.text(z+max(v)*.03,i,f.format(z),va='center',fontsize=14.5,color=I) for i,z in enumerate(v)]; fig.text(X-.012,Y+.137,t,fontsize=15.5,weight='bold',color=I)
fig.text(.683,.062,'예압 0.008 mm와 이의 휨까지 넣은 계산값이고, 시험한 값은 아님\n휠은 일부만 그렸고 회수로는 아직 없음',fontsize=13.5,color=S,va='top',linespacing=1.5)
fig.savefig(O+'작은웜_굵은웜_비교.png',dpi=85)
L=lambda f:store.load(f); 
h,b,c=L('rb1.pkl'),L('rb2.pkl'),[r for r in L('rc.pkl') if not r['ins']]

s=lambda R,i,k:sorted((r['D'],r[k]) for r in R if r['ins']==i and r['D']<5000)
plt.rcParams['axes.unicode_minus']=False
fig,A=plt.subplots(1,2,figsize=(16,8.2),facecolor='white'); fig.subplots_adjust(left=.05,right=.975,top=.76,bottom=.17,wspace=.17)
fig.text(.03,.935,'오목한 랙을 둥글게 말면: 고리가 클수록 많이 닿지만 랙에는 한참 못 미침',fontsize=23,weight='bold',color=I)
Z=[(h+b,False,'#257de0','장구형 웜, 고리 바깥'),(h+b,True,'#f47230','배불뚝이 웜, 고리 안쪽'),(c,False,'#00b894','곧은 원통 웜, 고리 바깥')]
for ax,k,t in((A[0],'nE','함께 힘을 받는 롤러 (개)'),(A[1],'TE','토크 평균 (N·m)')):
    for R,i,col,n in Z:
        v=s(R,i,k); ax.plot(*zip(*v),color=col,lw=2.2,marker='o',ms=8,mec='white',mew=1.5,label=n)
    ax.set_title(t,loc='left',fontsize=17,color=I,pad=12); ax.set_xlabel('고리(웜휠) 피치 지름 (mm)',fontsize=14.5,color=S); ax.set_xticks([320,500,650,800,1200],['320','500','650','800','1200']); ax.tick_params(labelsize=13.5,colors=S,length=0); ax.grid(axis='y',color='#e6e6e6',lw=1); ax.set_axisbelow(True); [ax.spines[q].set_visible(False) for q in('top','right','left')]; ax.spines['bottom'].set_color('#bbb'); ax.set_xlim(280,1260)
A[0].set_ylim(0,70); A[0].axhline(62,color=S,lw=1.8,ls=(0,(5,4))); A[0].text(330,64,'곧은 랙일 때 62개',fontsize=14.5,color=I); A[1].set_ylim(0,None); A[1].yaxis.set_major_formatter(lambda v,_:f'{v:,.0f}')
v=s(h+b,False,'nE'); 
for d in(0,-1): A[0].text(v[d][0],v[d][1]-6.5 if d else v[d][1]-6.5,f'{v[d][1]:.0f}개',ha='center',fontsize=14,color=I)
v=s(h+b,False,'TE'); A[1].text(v[0][0]+8,v[0][1]+420,f'{round(v[0][1],-2):,.0f}',ha='center',fontsize=14,color=I); A[1].text(v[-1][0]-20,v[-1][1]+250,f'{round(v[-1][1],-2):,.0f}',ha='center',fontsize=14,color=I)
fig.legend(*A[0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.024,.915),ncol=3,frameon=False,fontsize=15.5)
fig.text(.03,.035,'웜 피치 지름 약 80 mm, 나사 두 줄, 롤러 4 × 11.8, 예압 0.008 mm로 맞춘 계산값. 원통 웜은 롤러가 많이 닿아도 길이의 일부만 닿아 토크가 낮음.',fontsize=14,color=S)
fig.savefig(O+'고리지름_곡선.png',dpi=90)
for R,i,_,n in Z: print(n,[(int(r['D']),round(r['n'],1),round(r['nE'],1),int(r['T']),int(r['TE']),int(r['p5']),int(r['K']),int(r['rpm'])) for r in sorted(R,key=lambda r:r['D']) if r['ins']==i])
