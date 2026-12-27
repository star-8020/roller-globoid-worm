from simple2 import *; import simple; simple.UB[6]=32
from concurrent.futures import ProcessPoolExecutor
L_=[((200,20,40,4,10.4,w),np.array([b,d(sk),t0,lo,hi,r2,z0])) for w,b,sk,t0,lo,hi,r2,z0 in ((56,10,3.35,37,22,41.5,147.5,14),(64,7.5,3.45,36.5,24,43.4,147.8,16),(64,8,3.4,36,24,43,147.5,16),(64,8,3.45,36,24,43.2,147.8,16),(64,8,3.42,36,23.5,43,148,17),(64,9,3.4,36,23,42.5,147.8,16),(56,8,3.45,36,24,43.2,148,16))]
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex: list(ex.map(rep2,*zip(*L_)))
