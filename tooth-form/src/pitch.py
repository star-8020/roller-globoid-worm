from final import *; import sys
from concurrent.futures import ProcessPoolExecutor
def new(): f=Form(**P); f.table(); f.za=-14.; return f
def old(): f=Form(200.,148.,20,40,0.,16.,0.1,-15.,15.,0.,w=49.,dt=.15); f.table(); return f
def three(): f=Form(a=200.,r2=146.52,i=40/3,z2=40,gdeg=4.992,b=7.43,t0=43.17,lo=23.6,hi=42.68,z0=16.2,w=60.,dt=.15); f.table(); f.za=-14.; return f
def job(n):
    f=dict(new=new,old=old,three=three)[n](); out=[n+' as assumed: '+say(solve(f,nph=40))+f' | axes of neighbours as close as {min(axisgap(f,q,1.03*4/(f.a-f.r2*np.cos(max(f.lo,0))))[0] for q in np.linspace(f.lo,f.hi,21)):.2f} mm']
    for gap in (.02,.1):
        st,c0,c1=clearstep(f,gap); f.step=st; r,o=solve(f,nph=60,keep=True); out.append(f'{n} gap {gap}: centre pitch {c0:.2f}..{c1:.2f} mm, '+say(r))
    import pickle; pickle.dump((f.step,r,o),open(f'pitch_{n}.pkl','wb')); return '\n'.join(out)
if __name__=="__main__":
    with ProcessPoolExecutor(3) as ex:
        for x in ex.map(job,['new','old','three']): print(x,flush=True)
