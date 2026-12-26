from gen import *
from lattice import edge_deltas
D,d,G=setup(30,29,0,707221,28); eps=d['eps']; m=28
g=G(5); Z=QF(D,0,0); one=QF(D,1,0); w=omega(D)
det=g[0][0]*g[1][1]-g[0][1]*g[0][1]
Ginv=[[g[1][1]/det,(Z-g[0][1])/det],[(Z-g[0][1])/det,g[0][0]/det]]
# Z-basis of L# : Ginv * (e_j * {1,w})
gens=[]
for j in range(2):
    for c in (one,w):
        gens.append((Ginv[0][j]*c, Ginv[1][j]*c))
bas=zbasis(D,gens)
dl=edge_deltas(D)
def red(v):  # class mod L: coordinates of v in L# basis mod L ... use G v (in O^2) mod G O^2 -> canonical via coords of G v
    return tuple(v)
for k,de in enumerate(dl):
    Tm=[[ (de*bform(g,bas[a],bas[b])).trace() for b in range(4)] for a in range(4)]
    den=1
    for r in Tm:
        for x in r: den=lcmm(den,F(x).denominator)
    Ti=[[int(x*den) for x in r] for r in Tm]
    Tr,U=lll_gram(Ti)
    res=enum_short(Tr, den-1)   # T < 1
    vals=set()
    for nv,wv in res:
        v=[sum(wv[i]*U[i][j] for i in range(4)) for j in range(4)]
        vec=[Z,Z]
        for a in range(4):
            if v[a]: vec=[vec[t]+bas[a][t]*v[a] for t in range(2)]
        q=bform(g,vec,vec)
        vals.add((F(nv,den), q.is_integral()))
    print('edge',k,'#vecs T<1:',len(res), sorted(vals)[:12])
