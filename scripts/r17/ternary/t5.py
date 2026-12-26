from glue2 import *
D,d,G=setup(30,29,0,707221,28); eps=d['eps']
g1=G(5); g2=[[eps*x for x in row] for row in G(5)]
V1=tvecs(D,g1,QF(D,1,0),300000000); V2=tvecs(D,g2,QF(D,1,0),300000000)
detG=g1[0][0]*g1[1][1]-g1[0][1]*g1[0][1]
det2=g2[0][0]*g2[1][1]-g2[0][1]*g2[0][1]
for A in set(V1)&set(V2):
    # radius of k box: tp of N <=> (A/detG)(k-k*)^2 < det(L2-plane..)/... ; R*detG/A = det2/A^2 *detG/A ... compute: R = det2/A (= c2 - beta^2/A)
    for i in range(2):
        r=msqrt(emb(det2)[i]/emb(A)[i] * emb(detG)[i]/emb(A)[i]); print(A, i, r)
