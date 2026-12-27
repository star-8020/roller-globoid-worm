from t1 import *
print()
m=rep("present th0=15",200,148,20,40,0,16,15,-15,15,4,10.4,54)
np.set_printoptions(linewidth=200,suppress=True)
print("z",m.z[::4].round(1))
for j in range(0,41,5): print(np.degrees(m.th[j]).round(1),(m.G[j,::4,2]*1e3).round(1))
