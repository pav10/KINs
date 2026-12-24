import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from q import *
import sys
def checkR(P,a,b,c,r,t,n0,expect=True):
    Rg=R(t,n0)
    be=[(1,0),(0,1)]
    PP=list(P)+[t]
    seq=[PP[i%len(PP)] for i in range(2*r+6)]
    for x in seq: be.append(Rg.add(Rg.sc(x,be[-1]),be[-2]))
    B=lambda i: be[i+1]; al=lambda j:B(2*j-1); mu=lambda j:B(2*j)
    Pi=lambda i: seq[i-1]
    hyp = all(Pi(2*j+1)==a for j in range(1,r+1)) and all(Pi(2*j)==b for j in range(1,r+2)) and a==b*c*c
    fl = Pi(1)>a and Pi(2*r+3)>a
    G=[[al(1),Rg.sc(c,mu(1))],[Rg.sc(c,mu(1)),al(2)]]
    det=Rg.add(Rg.mul(G[0][0],G[1][1]),Rg.sc(-1,Rg.mul(G[0][1],G[0][1])))
    pos=(Rg.sign1(det)>0, Rg.sign2(det)>0, Rg.totpos(G[0][0]))
    def Q(v): return Rg.add(Rg.add(Rg.sc(v[0]*v[0],G[0][0]),Rg.sc(2*v[0]*v[1],G[0][1])),Rg.sc(v[1]*v[1],G[1][1]))
    n=b*c; v={1:(1,0),2:(0,1)}
    for j in range(3,r+3): v[j]=tuple(v[j-2][i]+n*v[j-1][i] for i in range(2))
    v[0]=tuple(v[2][i]-n*v[1][i] for i in range(2))
    ok=True
    vals=[Q(v[j]) for j in range(r+3)]
    for j in range(1,r+2): ok&=(vals[j]==al(j))
    ok&=(vals[0]==Rg.add(al(1),Rg.sc(-a,mu(0)))) and vals[0]==Rg.add(al(0),Rg.sc(Pi(1)-a,mu(0)))
    ok&=(vals[r+2]==Rg.add(al(r+1),Rg.sc(a,mu(r+1))))
    # indecomposable: delta = -mu'/sqrtD functional: Tr(delta x) = (x1*? ) compute via coordinates:
    # for x = x0+x1 y, m = m0+m1 y: (m x' - m' x)/sqrtD = m1*x0 - m0*x1 ... verify sign: = (m1 x0 - m0 x1)
    def f(m,x): return m[1]*x[0]-m[0]*x[1]
    for j,q in enumerate(vals):
        m=mu(min(j,r+1))
        ok&=(f(m,q)==1) and Rg.sign1(m)>0 and Rg.sign2(m)<0 and Rg.totpos(q)
    # brute-force decomposability check for small cases done elsewhere
    return hyp,fl,pos,ok,vals,Rg
def pal_cases():
    # P = [U, b,(a,b)^r, U] and nonsymmetric flanks via longer palindrome
    for r in range(1,7):
        for b in (1,2,3):
            for c in (1,2,3):
                a=b*c*c
                for U in (a-1,a,a+1,a+2,a+5):
                    if U<1: continue
                    yield [U]+[b]+[a,b]*r+[U],a,b,c,r
                    for U2 in (a-1,a,a+1,a+3):
                        if U2<1: continue
                        core=[U]+[b]+[a,b]*r+[U2]
                        for Z in ([],[1],[7],[2,3]):
                            Pm=core+Z+Z[::-1]+core[::-1]
                            yield Pm,a,b,c,r
if __name__=="__main__":
 cnt=0; bad=0; sharp=0; nonhyp=0
 for P,a,b,c,r in pal_cases():
     for (t,n0) in ring_for(P,3):
         D=t*t+4*n0
         if issq(D): continue
         # check CF
         cf=cf_quad(t,n0,len(P)+2)
         assert cf==[t]+list(P)+[t],(P,t,cf)
         hyp,fl,pos,ok,vals,Rg=checkR(P,a,b,c,r,t,n0)
         if not hyp: nonhyp+=1; continue
         if fl:
             cnt+=1
             if not (all(pos) and ok): bad+=1; print('COUNTEREXAMPLE',P,a,b,c,r,t,pos,ok)
         else:
             # flank fails: record whether positivity fails (sharpness)
             if not all(pos): sharp+=1
 print('hyp+flank cases',cnt,'bad',bad,'| flank-violating cases with non-positive det:',sharp,'| nonhyp',nonhyp)
 
