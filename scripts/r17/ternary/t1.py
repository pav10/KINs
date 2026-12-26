from hinge import *
D,d,G=setup(30,29,0,707221,28); eps=d['eps']
for g in (G(5),[[eps*x for x in row] for row in G(5)]):
    B=free_basis(D,2)
    Bm=[[bform(g,B[a],B[b]) for b in range(4)] for a in range(4)]
    T=[[int((Bm[a][b]).trace()) for b in range(4)] for a in range(4)]
    Tr,U=lll_gram(T); print([Tr[i][i] for i in range(4)])
print(G(5))
