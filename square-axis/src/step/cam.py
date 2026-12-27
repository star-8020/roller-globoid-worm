import store
import hand
for n,s in(('J','J_소형_롤러두줄'),('K','K_소형_롤러한줄'),('L','L_소형_나사한줄_롤러한줄'),('F','F_굵은3줄웜_두꺼운이')): hand.shot(s,store.OUT+f'/c_{n}.png',foc=(0,-30,0),scale=160)
