import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json, time
sys.path.insert(0,(_R + '/scripts/r16/odd'))
sys.set_int_max_str_digits(0)
import ovodd
from math import isqrt
def run(P,t,a,b,c,r):
    bc=b*c; ii=[i for i in range(1,bc) if isqrt(1+i*(bc-i))**2==1+i*(bc-i)]
    out=ovodd.certify(P,t,a,b,c,ii[0],r)
    return out[0] if isinstance(out,tuple) else out
if __name__=='__main__':
    for l in open(sys.argv[1]):
        z=json.loads(l); t0=time.time()
        rec=run(z['P'],z['t'],z['a'],z['b'],z['c'],z['r'])
        rec['sec']=round(time.time()-t0,1)
        print(json.dumps(rec),flush=True)
