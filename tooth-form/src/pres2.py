from verify2 import *; import pickle
f=Form(200.,148.,20,40,0.,16.,0.1,-15.,15.,0.,w=49.,dt=.15); f.table(); r,o=solve(f,nph=60,keep=True); print('present (step-320 as drawn)',say(r)); print([(round(x[4]*57.3,1),int(b)) for x,b in zip(o[::4],r[::4,1])]); pickle.dump((r,o),open('pres_r.pkl','wb'))
