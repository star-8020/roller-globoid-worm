
from opt3 import *
import pickle,sys
def st(a,i,s):
    lo,hi=[(8,37),(10,34)][s]; r2=147; mid=d((lo+hi)/2); r=a/r2-np.cos(mid); ph=np.arctan2(r,np.sin(mid)); b0=np.degrees(ph-mid); g0=np.cos(d(b0))*np.sin(mid)/(i*r*(a/r2)*np.sin(ph)); return np.array([b0-4,g0*1.1,[hi-5,(lo+hi)/2][s],lo,hi,r2])
if __name__=="__main__":
    K=[(190,24,48,4,10.4,56,0),(190,16,48,4,10.4,56,0),(190,16,32,5,14.4,56,0),(190,20,40,5,10.4,56,0),(190,20,40,5,14.4,56,0),(200,16,32,5,14.4,56,0),(190,20,40,4,10.4,70,0),(190,20,40,4,12.4,56,0)]
    J=[(k,s,st(k[0],k[1],s),38) for k in K for s in (0,1)]; out={}
    with ProcessPoolExecutor(4) as ex:
        for k,v,f in ex.map(job3,J):
            if k not in out or f<out[k][1]: out[k]=(v,f)
    for k in out: show3(k,out[k][0])
    pickle.dump(out,open('best5.pkl','wb'))
