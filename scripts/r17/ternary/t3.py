from glue2 import *
D,d,G=setup(30,29,0,707221,28); eps=d['eps']
g1=G(5); g2=[[eps*x for x in row] for row in G(5)]
V1=tvecs(D,g1,QF(D,1,0),300000000); V2=tvecs(D,g2,QF(D,1,0),300000000)
for A in set(V1)&set(V2):
    from sympy import factorint
    print(A, factorint(int(A.a)), V1[A], V2[A])
    for h in V1[A]: print(' ext1', ext_row(D,*h))
    for h in V2[A]: print(' ext2', ext_row(D,*h))
