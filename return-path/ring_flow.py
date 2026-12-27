# fixed outside return: groove ends run into a ring groove; roller moves at half worm speed in space. unit: rad, worm speed 1
import numpy as np
def run(starts,fingers,dt=.002,T=60):
    sp=4.6/52.; ring=[]; out=[[] for _ in range(fingers)]; nxt=[k*sp*.37 for k in range(starts)]; worst=9; occ=[]
    t=0
    # each start lays one roller every sp/(1/2) time (train slides at 1/2 relative to worm)
    while t<T:
        t+=dt
        for k in range(starts):
            nxt[k]-=dt*.5
            if nxt[k]<=0: ring.append(t+2*np.pi*k/starts); nxt[k]+=sp      # laid at groove end angle
        new=[]
        for a in ring:
            b=a+.5*dt; n=int(np.floor(b/(2*np.pi/fingers)))
            if n!=int(np.floor(a/(2*np.pi/fingers))): out[n%fingers].append(t)
            else: new.append(b)
        ring=new
        if t>30:
            m=np.sort(np.mod(ring,2*np.pi)); d=np.diff(np.r_[m,m[0]+2*np.pi]); worst=min(worst,d.min()/sp); occ.append(len(ring))
    g=[np.diff([x for x in o if x>30]) for o in out]
    print(starts,'starts',fingers,'fingers: closest spacing/normal',round(worst,2),'| rollers in ring',min(occ),max(occ),'| outflow gap/normal per finger',[(round(x.min()/(2*sp),2),round(x.max()/(2*sp),2)) for x in g])
run(1,1);run(2,1);run(2,2)
print('train speed at 660 rpm m/s',52e-3*660*2*np.pi/60/2, 'rollers per s',52*660*2*np.pi/60/2/4.6)
