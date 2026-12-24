from common import *
import common, verify
from complete import steinitz_ideal, is_principal
from lattice import hnf
# re-run witness construction capturing basis: monkeypatch lattice_classes
def lc(D,d,a,gens):
    one=QF(D,1); w=omega(D); z=QF(D,0)
    G=[[one/a,z],[z,d/a]]
    vecs=[]
    for g in gens: vecs+= [(g.x,g.y),(w*g.x,w*g.y)]
    rows=[[v[0].a,v[0].b,v[1].a,v[1].b] for v in vecs]
    den=lcm(*[F(c).denominator for r in rows for c in r])
    H=[h for h in hnf([[int(F(c)*den) for c in r] for r in rows]) if any(h)]
    basis=[(QF(D,F(h[0],den),F(h[1],den)),QF(D,F(h[2],den),F(h[3],den))) for h in H]
    fd=FieldData(D)
    I=steinitz_ideal(fd,G,basis)
    # volume ideal = det(G) * I^2 ; unimodular iff N(det G)*N(I)^2 == 1
    detG=(one/a)*(d/a)
    NI=abs((I[0]*I[1].conj()-I[0].conj()*I[1]).b)   # index-type quantity
    # norm of ideal with Z-basis I: |det of coordinates| relative to O
    def coords(x):
        if D%4==1: return (x.a-x.b, 2*x.b)
        return (x.a,x.b)
    c0,c1=coords(I[0]),coords(I[1]); NI=abs(c0[0]*c1[1]-c0[1]*c1[0])
    vol=detG.norm()*NI*NI
    print('   vol norm =',vol,' Steinitz principal (free):',is_principal(fd,I),flush=True)
    return 4,[],True,[]
verify.lattice_classes=lc
for x in sys.argv[1:]:
    A,q,n=map(int,x.split(',')); print(x, end=' '); r=verify.run(A,q,n); print('  ',r['wit'])
