from asm import *; from OCP.Bnd import Bnd_Box; from OCP.BRepBndLib import BRepBndLib
def jl(k):
    th,l=k; job(k); import asm; c=boole(BRepAlgoAPI_Common,moved(asm._c['W'],wheel_tr(np.radians(th),l)),moved(asm._c['w'],turn(AXW,np.radians(th)*P['i'])),par=False); out=[]
    for s in solids(c):
        b=Bnd_Box(); BRepBndLib.Add_s(s,b); q=np.array(b.Get()).round(1); out.append((round(props(s),2),q.tolist(),round(float(np.hypot((q[1]+q[4])/2,(q[2]+q[5])/2)),1)))
    return k,out
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex:
        for k,o in ex.map(jl,[(1.3,0),(2.9,0)]):
            print(k); [print('   ',x) for x in o]
