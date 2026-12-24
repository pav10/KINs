from verify import *
import json
for n in range(2,9):
    for q in range(2,9):
        for A in (1,q*q-1):
            if q**(2*n)*A>10**13: continue
            r=run(A,q,n)
            if r: print(json.dumps(r),flush=True)
