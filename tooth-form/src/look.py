import sys,pickle; from opt3 import *; from verify import run
np.set_printoptions(linewidth=220,suppress=True)
def look(k,v):
    o=show3(k,v); m=o[5]; print('z',m.z[::4].round())
    for j in range(0,len(m.th),8): g=m.G[j,::4]*1e3; print(np.degrees(m.th[j]).round(1),'rho',round(m.a-m.r2*np.cos(m.th[j]),1),'mid',g[:,2].round(0).astype(int),'| in',g[:,0].round(0).astype(int),'| out',g[:,4].round(0).astype(int))
    a,i,z2,D,L,w,_=k; run(a,v[5],i,z2,v[1],v[0],v[2],v[3],v[4],D,L,w)
b=pickle.load(open('best3.pkl','rb')); k=(190,20,40,4,10.4,56,0); look(k,b[k][0])
look((200,20,40,4,10.4,56,0),np.array([11.1,d(3.10),24.2,17,43,147.]))
look((200,20,40,4,10.4,56,0),np.array([20.2,d(2.66),21.5,15,38,147.]))
