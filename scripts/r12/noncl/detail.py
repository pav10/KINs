import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys, json
from s2nc import *
def detail(D, want):
    fd=FieldData(D); ar=fd.ar; two=QF(D,2); half=F(1,2)
    ed,s=edges(D); nu,mu,u=ed[0]; k=int(-mu.norm())
    eps=nu+mu*u
    seen=set()
    for a,b,al,be,b2 in frames(D):
        c=cval(D,b2,nu,mu)
        if c<0: continue
        A=NCDisc(ar, ar.from_qf(al*two), ar.from_qf(b2), ar.from_qf(be*two))
        G2=[[al*two,b2],[b2,be*two]]; G=[[al,b2*half],[b2*half,be]]
        for P,gens,m in A.isotropic_submodules():
            if not m: continue
            basis=overlattice_basis(fd,G2,gens)
            er=edge_roots(D,G,G2,basis)
            allv=[v for vals,_ in er for v in vals]
            n=len(classes_of(allv))
            if n<want: continue
            def jof(v):
                for m in range(-4,5):
                    w=v
                    for _ in range(abs(m)): w=w*(eps if m>0 else eps.inv())
                    x=(w-QF(D,1))*mu.inv()
                    if x.b==0 and x.a.denominator==1 and 0<=x.a<u: return (int(x.a),m%2)
                return None
            J=[sorted(jof(v) for v in vals) for vals,_ in er]
            d=(al*be*4-b2*b2)
            import cypari2; pari=cypari2.Pari()
            dl0=edge_deltas(D)[0]
            T2=[[int((dl0*Bform(G2,basis[i],basis[j_])).trace()) for j_ in range(4)] for i in range(4)]
            nn=int(pari.matdet(pari.matrix(4,4,[x for r in T2 for x in r])))//k**2
            idx=F(int(d.norm()),nn)
            key=(tuple(J[0]),tuple(J[1]))
            if key in seen: continue
            seen.add(key)
            y=(b2-QF(D,int(c)))*mu.inv()
            print('D',D,'u',u,'k',k,'classes',n,'frame x=(%d,%d) c=%d y=%s'%(a,b,c,y.a),'N(d)=',d.norm(),'idx^2',idx,'n=',nn,'gens',gens,'J1',J[0],'J2',J[1],'roots',[r for _,r in er])
if __name__=='__main__':
    detail(int(sys.argv[1]),int(sys.argv[2]))
