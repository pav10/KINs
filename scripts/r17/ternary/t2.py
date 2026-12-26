from glue2 import *
import sys
D,d,G=setup(30,29,0,707221,28); eps=d['eps']
i2=int(sys.argv[1]); cap=int(sys.argv[2])
g1=G(5); g2=[[eps*x for x in row] for row in G(i2)]
V1=tvecs(D,g1,QF(D,1,0),cap); V2=tvecs(D,g2,QF(D,1,0),cap)
com=set(V1)&set(V2); print("common",len(com))
best=0
for A in com:
    for h1 in V1[A]:
        for h1p in V2[A]:
            for G3 in build(D,g1,h1,g2,h1p):
                dt=check_classical_tp(G3)
                cl,per=classes(D,G3)
                print(A, 'detN', dt, dt.norm(), len(cl), [len(v) for v in per]); best=max(best,len(cl))
print('best',best)
