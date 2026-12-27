from pitch import *; import pickle
def lng(): f=Form(200.,148.,20,40,0.,16.,0.1,-25.5,25.5,0.,w=49.,dt=.25); f.table(); return f
def pct(r): return f"T min {r[:,0].min():.0f}, 5 % {np.percentile(r[:,0],5):.0f}, mean {r[:,0].mean():.0f} | loaded min {r[:,1].min():.0f}, 5 % {np.percentile(r[:,1],5):.0f}, mean {r[:,1].mean():.1f} | above 30 % mean {r[:,2].mean():.1f} | facing {r[:,3].mean():.0f}"
def job(n):
    f=dict(new=new,old=old,three=three,long=lng)[n](); f.step,c0,c1=clearstep(f,.1); rng=np.random.default_rng(1); f.rnd=rng.random(180); r,o=solve(f,nph=180,keep=True); pickle.dump((f.step,r,o),open(f'fair_{n}.pkl','wb')); out=[f'{n}: centre pitch {c0:.2f}..{c1:.2f} mm. '+pct(r)]
    R=np.concatenate([solve(f,nph=30,err=np.random.default_rng(k).uniform(-3,3,40)/1e3) for k in range(4)]); out.append('   teeth +-3 um: '+pct(R)); return '\n'.join(out)
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex:
        for x in ex.map(job,['new','old','three','long']): print(x,flush=True)
