"""Per-lattice survey over all maximal lattices of all R1 frames: per edge (#norm-1 pairs, #values), Q_E,
sigma-pairing of edges, n = N(vol M), s_sq.  Usage: survey.py out.jsonl D..."""
import sys, json, time
sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from complete import FieldData, frames, DiscModule, overlattice_basis, class_count
from lattice import edge_deltas, enum_short_reduced, vec_value, Bform, _balance
from indec import normalize_unit
from rqf import QF
from fractions import Fraction as F

def det4(T):
    from fractions import Fraction
    A=[[Fraction(x) for x in r] for r in T]; d=Fraction(1)
    for i in range(4):
        p=next((r for r in range(i,4) if A[r][i]!=0),None)
        if p is None: return 0
        if p!=i: A[i],A[p]=A[p],A[i]; d=-d
        d*=A[i][i]
        for r in range(i+1,4):
            f=A[r][i]/A[i][i]
            for c in range(i,4): A[r][c]-=f*A[i][c]
    return int(d)

def edges(D):
    fd=FieldData(D); dl=edge_deltas(D)
    Delta = D if D%4==1 else 4*D
    Qs=[int(d.norm()*Delta) for d in dl]
    keys=[(d.a,d.b) for d in dl]
    sig=[]
    for d in dl:
        c=_balance(normalize_unit(d.conj(), fd.u), fd.u)
        sig.append(keys.index((c.a,c.b)) if (c.a,c.b) in keys else -1)
    return fd, dl, Qs, sig

def run(D, out):
    t=time.time()
    fd, dl, Qs, sig = edges(D)
    pats={}
    nl=0
    for key, al, be, b in frames(fd):
        A = DiscModule(fd.ar, fd.ar.from_qf(al), fd.ar.from_qf(b), fd.ar.from_qf(be))
        G=[[al,b],[b,be]]
        for _, gens, m in A.isotropic_submodules():
            if not m: continue
            nl+=1
            basis=overlattice_basis(fd,G,gens)
            ks=[];nv=[];allv=[];n=None
            for e,d in enumerate(dl):
                Td=[[int((d*Bform(G,basis[a],basis[c])).trace()) for c in range(4)] for a in range(4)]
                if n is None:
                    dt=det4(Td); assert dt%(Qs[e]**2)==0; n=dt//Qs[e]**2
                sv=enum_short_reduced(Td,1)
                vals=[]
                for _,vv in sv:
                    v=vec_value(D,G,basis,vv)
                    if v not in vals: vals.append(v)
                ks.append(len(sv)); nv.append(len(vals)); allv+=vals
            ssq=class_count(allv)
            k=(n,tuple(ks),tuple(nv),ssq)
            if k not in pats: pats[k]=[0,dict(frame=[str(al),str(be),str(b)],gens=[list(g) for g in gens])]
            pats[k][0]+=1
    rec=dict(D=D,s=len(dl),Q=Qs,sig=sig,nlat=nl,pats=[dict(n=k[0],k=k[1],v=k[2],ssq=k[3],cnt=c,ex=ex) for k,(c,ex) in sorted(pats.items())],sec=round(time.time()-t,1))
    open(out,'a').write(json.dumps(rec)+'\n')
    print(D,rec['s'],Qs,sig,nl,rec['sec'],flush=True)

if __name__=='__main__':
    for D in map(int,sys.argv[2:]): run(D,sys.argv[1])
