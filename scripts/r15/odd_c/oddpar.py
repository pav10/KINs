# parity of h = K(P) for the odd shapes of Thm C4; depends on r mod 3 only (A_1^3 = I mod 2, A_even^2 = I mod 2)
import sys; sys.path.insert(0,'.')
from olib import tvals_any
for r in range(1,13):
    a=[]; b=[]
    for V in (10,11):
        P=[9]*(2*r+1)+[V,V]+[9]*(2*r+1); a.append((V,tvals_any(P)[0]%2))
        for w in (10,11):
            P=[9]*(2*r+1)+[V,w,w,V]+[9]*(2*r+1); b.append((V,w,tvals_any(P)[0]%2))
    print(r, r%3, "s=4r+5:",a, any(x[1] for x in a), " s=4r+7:", any(x[2] for x in b), [x for x in b if x[2]][:1])
