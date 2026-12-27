from conv import *
for dt in(.25,.12,.07):
    f=Form2('L',dt=dt); f.table(); f.rnd=np.random.default_rng(1).random(60); r=solve(f,nph=60); print(dt,say(r)+' p5 %.0f'%np.percentile(r[:,0],5),flush=True)
