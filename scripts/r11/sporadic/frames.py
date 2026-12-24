from common import *
from complete import DiscModule, admissible_b, _canon, evaluate
from rqf import same_square_class
def analyse(A,q,n,verbose=True):
    B,c0,disc,D,ok=field(A,q,n); assert ok
    g,gc,eta,v1=elems(A,q,n,D,disc); one=QF(D,1)
    fd=FieldData(D); ar=fd.ar
    names={}
    for e in range(-6,7):
        u=pw(eta,e) if e>=0 else pw(eta.conj(),-e)
        for j in range(0,2*n+2):
            names[(u*pw(g,j)).a,(u*pw(g,j)).b]="e^%d g^%d"%(e,j)
            if j: names[(u*pw(gc,j)).a,(u*pw(gc,j)).b]="e^%d g'^%d"%(e,j)
    def nm(x):
        for k in (1,2,3,4,5,6):
            for s in (1,-1):
                y=x*F(s,k)
                if (y.a,y.b) in names: return ("" if s==1 else "-")+("" if k==1 else "%d*"%k)+names[y.a,y.b]
        return "?N=%s"%x.norm()
    cls=[one,g,eta,eta*g]; cn=['1','g','e','eg']
    def cl(x):
        for i,c in enumerate(cls):
            if same_square_class(x,c): return cn[i]
    nonunit=[i for i,r in enumerate(fd.reps) if r.norm()!=1]
    seen=set(); best=0; stats={}
    for i in nonunit:
        for j in nonunit:
            if j<i: continue
            al,be=fd.reps[i],fd.reps[j]
            if cl(al)==cl(be): continue
            for b in admissible_b(fd,al,be):
                key=_canon(fd,i,j,b)
                if key in seen: continue
                seen.add(key)
                Am=DiscModule(ar,ar.from_qf(al),ar.from_qf(b),ar.from_qf(be))
                G=[[al,b],[b,be]]; d=al*be-b*b
                mx=0; sets=set()
                for Pm,gens,m in Am.isotropic_submodules():
                    if not m: continue
                    k,cls_,pe,basis=evaluate(fd,G,gens)
                    S=tuple(sorted(set(cl(x) for x in cls_)))
                    sets.add(S); mx=max(mx,k)
                best=max(best,mx)
                if verbose: print("  a=%-10s c=%-10s b=%-12s d=%-14s Nd=%s  max=%d %s"%(nm(al),nm(be),nm(b),nm(d),factorint(int(d.norm())),mx,sorted(sets,key=len)[-1]))
    print("A,q,n=",A,q,n,"D=",D,"frames",len(seen),"best",best,flush=True)
if __name__=='__main__':
    for x in sys.argv[1:]:
        A,q,n=map(int,x.split(',')); analyse(A,q,n)
