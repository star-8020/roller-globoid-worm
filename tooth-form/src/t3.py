from t1 import *
print()
np.set_printoptions(linewidth=200,suppress=True)
m=rep("present th0=-15",200,148,20,40,0,16,-15,-15,15,4,10.4,54)
for j in range(0,41,5): print(np.degrees(m.th[j]).round(1),(m.G[j,::4,2]*1e3).round(1))
for g in (.03,.04,.053,.065):
  for t0 in (17,20,24,30): m=rep(f"outer g{g} t0 {t0}",200,148,20,40,g,14,t0,17,43,4,10.4,40)
m=rep("",200,148,20,40,.053,14,20,17,43,4,10.4,40)
for j in range(0,41,5): print(np.degrees(m.th[j]).round(1),(m.G[j,::4,2]*1e3).round(1))
