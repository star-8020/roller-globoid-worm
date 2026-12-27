import opt6; opt6.UB[6]=32.
import simple2 as S; from simple2 import *
import simple; simple.UB[6]=32.
D=[((200,20,40,4,10.4,66.),X0+[-1,.003,-2,0,0,0,5],0,26,.25,.2),((200,20,40,4,10.4,76.),X0+[-1,.003,-2,0,0,0,10],1,26,.25,.2),((200,20,40,4,10.4,56.),X0+[-1,.003,-2,0,0,0,4],2,26,.25,.2),((200,20,40,4,10.4,86.),X0+[-1,.003,-2,0,0,0,14],3,26,.25,.2)]
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(j2,D))
    for k,v,f in R: rep2(k,v)
    pickle.dump(R,open('simple3.pkl','wb'))
