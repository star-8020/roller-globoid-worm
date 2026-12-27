import sys; from opt1 import *
def job2(k): return job(k)
J=dict(
 A=[(180,r2,20,40,lo,hi,4,10.4,w) for (lo,hi) in((12,34),(10,37)) for r2 in (146,148) for w in(46,56)]+[(190,147,20,40,lo,hi,4,10.4,56) for (lo,hi) in((12,34),(15,38),(12,42))]+[(200,147,20,40,lo,hi,4,10.4,56) for (lo,hi) in((12,34),(15,38),(17,43))],
 B=[(185,147,20,z,12,36,4,10.4,56) for z in (30,60)]+[(185,147,i,40,12,36,4,10.4,56) for i in(10,13.3333)]+[(185,147,20,40,12,36,D,L,56) for D,L in((3,10.4),(5,14.4),(4,14.4),(4,18.4))]+[(220,148,20,40,lo,hi,4,10.4,56) for (lo,hi) in((12,34),(17,43))]+[(185,147,20,40,12,36,4,10.4,w) for w in(66,76)])
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(job2,J[sys.argv[1]]): show(r)
