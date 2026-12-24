"""v(D) = max #{A.gB : g in T} over valid (A,B) (Theorem A), for all squarefree D in [lo,hi) with an element of norm -2.
Compare with the asymptotic criterion C(D).  Output: one line per D with v<12 and C true (exceptions), summary."""
import sys, math, cypari2
from fam import TT, act, dot
pari=cypari2.Pari(); pari.allocatemem(10**9)
def reps(n):
    r=math.isqrt(n); out=[]
    for a in range(-r,r+1):
        for b in range(-r,r+1):
            c2=n-a*a-b*b
            if c2<0: continue
            c=math.isqrt(c2)
            if c*c==c2 and math.gcd(a,b,c)==1:
                out.append((a,b,c))
                if c: out.append((a,b,-c))
    return out
def vmax(D):
    best=0; arg=None
    for n1 in pari.divisors(D):
        n1=int(n1); n2=D//n1
        if n1>n2: continue
        # validity (norm classes); roles symmetric for the count
        if D%4==2:
            odd=n1 if n1%2 else n2
            if odd%8!=3: continue
        elif D%8==3:
            pass
        else:
            if n1%8!=3 or n2%8!=3: continue
        if n1%8 in (0,4,7) or n2%8 in (0,4,7): continue
        As=[v for v in reps(n1) if v[0]>=v[1]>=v[2]>=0]
        Bs=reps(n2)
        for A in As:
            gA=[act(g,A) for g in TT]
            for B in Bs:
                k=len({dot(x,B) for x in gA})
                if k>best: best=k; arg=(A,B)
                if best==12: return best,arg
    return best,arg
def C(D):
    f=[int(p) for p in pari.factor(D)[0]]
    if D%4==2: return D!=6 and any(p%8==3 for p in f)
    if D%8==3: return len(f)>=2 and not (len(f)==2 and f[0]==3)
    return sum(p%8==3 for p in f)>=2 and not (len(f)==2 and f[0]==3)
def norm_m2(D):
    for p in pari.factor(D)[0]:
        if int(p)>2 and int(p)%8 not in (1,3): return False
    # solvability of x^2 - D y^2 = -2 (or -8 for D = 1 mod 8) via the class group: p2 principal with generator of norm -2
    bnf=pari.bnfinit(pari('x^2-%d'%D),1)
    return len(pari.bnfisintnorm(bnf,-2))>0
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    nD=0; hist={}; exc=[]; viol=[]
    for D in range(lo,hi):
        if D%8 not in (1,2,3,6) or not pari.issquarefree(D): continue
        if not norm_m2(D): continue
        nD+=1; v,arg=vmax(D); c=C(D)
        hist[(D%8,c,v)]=hist.get((D%8,c,v),0)+1
        if c and v<12: exc.append((D,v)); print('EXC',D,v,arg,flush=True)
        if (not c) and v>=7: viol.append((D,v)); print('VIOL',D,v,arg,flush=True)
        if len(sys.argv)>3: print(D,v,c,arg)
    print('range',lo,hi,'fields with norm -2:',nD)
    for k in sorted(hist): print(' D mod 8 =',k[0],'C =',k[1],'v =',k[2],':',hist[k])
    print('exceptions (C true, v<12):',exc)
    print('violations:',viol)
