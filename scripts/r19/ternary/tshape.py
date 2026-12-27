import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, time, random
sys.path.insert(0,(_R + '/scripts/r18/ternary'))
from run3 import edges_raw, shapes
from evalv import evalY
D=int(sys.argv[1]); k=int(sys.argv[2]); n=int(sys.argv[3])
s,E=edges_raw(D); al,mu,u=E[k]
Ys=shapes(al,mu,u); random.seed(1); sm=random.sample(Ys,n)
t=time.time()
for Y in sm:
    r=evalY(D,k,Y,verbose=False)
print("avg %.3fs"%((time.time()-t)/n), r)
