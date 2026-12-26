from base import *
from lattice import lll_gram, enum_short
import itertools, sys, time
def tvecs(D,g,kappa,cap):
    """vectors v (as K^2 tuples) of free lattice O^2 with Tr(kappa Q(v)) <= cap; returns dict value->list of v"""
    B=free_basis(D,2); n=4
    Bm=[[bform(g,B[a],B[b]) for b in range(n)] for a in range(n)]
    T=[[int((kappa*Bm[a][b]).trace()) for b in range(n)] for a in range(n)]
    Tr,Um=lll_gram(T); out={}
    for nv,w in enum_short(Tr,cap):
        v=[sum(w[i]*Um[i][j] for i in range(n)) for j in range(n)]
        vec=[QF(D,0,0)]*2
        for a_ in range(n):
            if v[a_]: vec=[vec[k]+B[a_][k]*v[a_] for k in range(2)]
        val=bform(g,vec,vec)
        out.setdefault(val,[]).append(tuple(vec))
    return out
if __name__=="__main__":
    D,d,G=setup(30,29,0,707221,28)
    eps=d['eps']
    g1=G(5); g2=[[eps*x for x in row] for row in G(int(sys.argv[1]))]
    cap=int(sys.argv[2]); kap=QF(D,1,0)
    t=time.time()
    V1=tvecs(D,g1,kap,cap); V2=tvecs(D,g2,kap,cap)
    com=set(V1)&set(V2)
    print(len(V1),len(V2),len(com),time.time()-t)
    for A in sorted(com,key=lambda x:x.trace())[:30]: print(A, A.norm(), len(V1[A]),len(V2[A]))
