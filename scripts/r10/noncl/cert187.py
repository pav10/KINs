import sys
from qbuild import *
from rqf import QF
from lattice import Bform
D=int(sys.argv[1]); c=F(1,int(sys.argv[2])); A0=tuple(map(int,sys.argv[3].split(','))); B0=tuple(map(int,sys.argv[4].split(','))); sg=int(sys.argv[5])
X=Xmat(c*sg,A0,B0); print('X',X)
dls=edge_deltas(D); Qs=edge_info(D)
for k,dl in enumerate(dls):
    try: er,cl,G,basis=certify(D,A,X,dl)
    except AssertionError: print('edge',k,'Q',Qs[k],'not integral'); continue
    print('edge',k,'Q',Qs[k],'delta',dl)
    print(' G =',[[str(x) for x in r] for r in G])
    print(' basis =',[(str(x),str(y)) for x,y in basis])
    two=QF(D,2)
    print(' classical?', all(Bform(G,x,y).is_integral() for x in basis for y in basis))
    print(' det G =', G[0][0]*G[1][1]-G[0][1]*G[1][0])
    for j,(vals,nr) in enumerate(er):
        print('  edge',j,'Q',Qs[j],'rootpairs',nr,'distinct values',len(vals), [str(v) for v in vals] if j==k else '')
    print(' square classes over all edges:',len(cl))
    break
