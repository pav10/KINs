"""Exact certificate for one (D, A0, B0, sg): rebuild the O-lattice from X = sg*L_A R_B on the Hurwitz order,
check Q(M) in O, 2B(M,M) in O, non-classical, det 2B unit; evaluate the 24 roots of (M,b_E) on every Q_E=2 edge;
compare with the closed formula mu*(sqrtD + f)/2 (f = -sg*A.gB); count values and square classes mod (K^x)^2.
usage: cert.py D a1,a2,a3 b1,b2,b3 [sg] [full]"""
import sys, itertools
R=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..")+"/"
sys.path[:0]=[R+'scripts/r10/noncl',R+'scripts/r9/noncl',R+'src']
from qbuild import *
from xmodel import build_lattice, certify
from lattice import Bform
from nc_complete import classes_of, vec_value
from rqf import QF
from fam import TT, act, dot
def run(D,A0,B0,sg=1,full=False,verbose=True):
    X=Xmat(F(sg),A0,B0); assert X is not None
    dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==2]
    assert ks, 'no Q=2 edge'
    out=dict(D=D,A=A0,B=B0,sg=sg,edges=ks,n_edges=len(dls)); res=[]
    allv=[]
    for k in ks:
        dl=dls[k]
        G,basis=build_lattice(D,A,X,dl); two=QF(D,2)
        ok=all(Bform(G,x,x).is_integral() and all((Bform(G,x,y)*two).is_integral() for y in basis) for x in basis)
        if not ok:
            assert D%8==1; res.append(dict(edge=k,integral=False)); continue
        cl=all(Bform(G,x,y).is_integral() for x in basis for y in basis)
        # b_E Gram on the Z-basis must be the D4 Gram A
        T2=[[(dl*Bform(G,basis[a],basis[b])*two).trace() for b in range(4)] for a in range(4)]
        assert T2==A
        vals=[]
        for v in ROOTS:
            val=vec_value(D,G,basis,v)
            assert (dl*val).trace()==1 and val.is_tot_pos() and val.is_integral()
            if val not in vals: vals.append(val)
        # closed formula
        mu=(dl*QF(D,0,-2 if D%4!=1 else -1)).conj(); assert mu.norm()==-2
        den=2 if D%4!=1 else 4
        pred=set()
        for g in TT:
            f=-sg*dot(A0,act(g,B0)); w=mu*(QF(D,f,1))*F(1,den); pred.add((w.a,w.b))
        assert pred=={(v.a,v.b) for v in vals}, 'formula mismatch'
        ncl=len(classes_of(vals)); allv+=vals
        res.append(dict(edge=k,mu=str(mu),values=len(vals),classes=ncl,classical=cl))
    out['per_edge']=res; out['classes_Q2_edges_together']=len(classes_of(allv))
    if full:
        er,cl,G,b=certify(D,A,X,dls[[r['edge'] for r in res if 'values' in r][0]])
        out['full_per_edge']=[len(e[0]) for e in er]; out['full_classes']=len(cl)
    return out
if __name__=='__main__':
    D=int(sys.argv[1]); A0=tuple(map(int,sys.argv[2].split(','))); B0=tuple(map(int,sys.argv[3].split(',')))
    sg=int(sys.argv[4]) if len(sys.argv)>4 else 1
    import json,time; t0=time.time()
    r=run(D,A0,B0,sg,full=len(sys.argv)>5); r['sec']=round(time.time()-t0,1); print(json.dumps(r))
