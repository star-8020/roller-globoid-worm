import store
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; import glob
[fm.fontManager.addfont(x) for x in glob.glob('/usr/share/fonts/truetype/nanum/NanumGothic*.ttf')]; plt.rcParams['font.family']='NanumGothic'; D=store.OUT+'/'
P=[(D+'form-options/E_직각축.png','E  지금의 직각 축 안','함께 받는 롤러 5개 · 1,460 N·m · 39rpm','웜 Ø143 × 116 mm · 순환로 4개'),
(store.OUT+'/c_F.png','F  굵은 3줄 웜 (추천)','함께 받는 롤러 8개 · 2,500 N·m · 34rpm','직각 축 · 웜 Ø201 × 114 mm · 순환로 6개'),
(store.OUT+'/c_G.png','G  롤러 두 줄','함께 받는 롤러 22개 · 3,400 N·m · 30rpm','직각 축 · 웜 Ø204 × 114 mm · 순환로 12개'),
(store.OUT+'/c_H.png','H  휠 안쪽 웜','함께 받는 롤러 7~8개 · 2,650 N·m · 30rpm','직각 축 · 웜 Ø199 × 112 mm · 순환로 6개'),
(D+'form-options/A_두조각웜.png','A  두 조각 웜 (축 3.4° 기울임)','함께 받는 롤러 13개 · 2,060 N·m · 21rpm','웜 Ø200 × 215 mm · 웜 부품 3개')]
fig=plt.figure(figsize=(18,12.6),facecolor='white'); fig.text(.02,.955,'직각 축에서 롤러를 더 많이 물리는 안 (같은 방향, 같은 축척)',fontsize=25,weight='bold',color='#111')
for k,(f,t,b,a) in enumerate(P):
    c,r=k%3,k//3; x,y=.012+c*.33,.5-r*.475; im=plt.imread(f)[20:1000,150:1350]; ax=fig.add_axes([x,y+.095,.315,.335]); ax.imshow(im); ax.axis('off'); fig.text(x+.012,y+.068,t,fontsize=19,weight='bold',color='#111'); fig.text(x+.012,y+.038,b,fontsize=16,color='#111'); fig.text(x+.012,y+.012,a,fontsize=14.5,color='#444')
ax=fig.add_axes([.76,.205,.2,.19]); n=['E','F','G','H','A']; v=[37,66,36,60,60]; b=ax.barh(range(5),v,color=['#9aa7b5','#2f6fd0','#9aa7b5','#9aa7b5','#9aa7b5'],height=.62); ax.invert_yaxis(); ax.set_yticks(range(5),n,fontsize=16); ax.set_xticks([]); [s.set_visible(False) for s in ax.spines.values()]; ax.tick_params(length=0); [ax.text(q+1.2,i,str(q),va='center',fontsize=15,color='#111') for i,q in enumerate(v)]
fig.text(.725,.415,'비틀림에 버티는 정도 (N·m/초각, 어림)',fontsize=16.5,weight='bold',color='#111')
fig.text(.725,.175,'톱니와 나사산의 휨까지 넣은 값. 클수록 단단함\n\n토크는 평균값이고 G는 톱니가 약해 낮춘 값\n주황과 파랑: 서로 반대 방향 힘을 받는 롤러\n휠은 일부만 그렸고 회수로는 아직 없음\n모두 계산값이며 만들거나 시험하지 않음',fontsize=14.5,color='#333',va='top',linespacing=1.5)
fig.savefig(D+'직각축_비교.png',dpi=90)
