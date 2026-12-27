import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r18/ternary'))
from evalv import evalY
from pencil import run
D=int(sys.argv[1]); B=int(sys.argv[2]); minc=int(sys.argv[3])
res=run(D,B,minc,show=False)
print("candidates",len(res),flush=True)
best=0
for cnt,Y in res:
    r=evalY(D,0,Y,verbose=False)
    if r is None: print("skip",Y); continue
    print(cnt,Y,r,flush=True)
    best=max(best,r[0])
print("best",best)
