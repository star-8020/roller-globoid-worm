
from opt3 import *
import pickle,sys
if __name__=="__main__":
    b=pickle.load(open('best3.pkl','rb')); J=[]
    for (k,(v,f)) in b.items():
        a,i,*_=k
        if v[1]>.2: continue
        J.append((k[:6]+(1,),0,v,55))
    t=[x for x in J if x[0][0]==190]; J+=[(x[0],1,x[2],55) for x in t]+[((180,20,40,4,10.4,56,1),0,np.array([8,.075,17,9,34,146.]),55)]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job3,J))
    out={}
    for k,v,f in R:
        show3(k,v)
        if k not in out or f<out[k][1]: out[k]=(v,f)
    pickle.dump(out,open('best4.pkl','wb'))
