"""search one-parameter families: A fixed, B = tP+R, D(t)=|A|^2|B|^2, u(t)^2 - D v^2 = -2 identically."""
import itertools, math
from fractions import Fraction as F
def T():
    out=[]
    for sh in range(3):
        for e in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]:
            out.append((sh,e))
    return out
TT=T()
def act(g,B):
    sh,e=g; return tuple(e[i]*B[(i+sh)%3] for i in range(3))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def n2(a): return dot(a,a)
if __name__=='__main__':
    R_=range(-9,10)
    for A in [(1,1,0),(3,1,1),(2,1,1),(3,2,1),(4,1,0),(3,3,1),(5,1,1),(4,3,1),(3,2,2),(5,3,1)]:
        a=n2(A); found=0
        for P in itertools.product(range(0,10),repeat=3):
            if P<=(0,0,0) or math.gcd(*P)!=1: continue
            w2=F(n2(P),a)
            if w2.denominator!=1 or math.isqrt(w2.numerator)**2!=w2.numerator: continue
            w=math.isqrt(w2.numerator)
            for R in itertools.product(R_,repeat=3):
                N=cross(P,R); nn=n2(N)
                if nn==0 or nn%2: continue
                j2=nn//2; j=math.isqrt(j2)
                if j*j!=j2 or w%j: continue
                if not (0<=dot(P,R)<n2(P)): continue   # normalise R mod P
                # 12 linear forms A.g(tP+R) distinct?
                forms={(dot(A,act(g,P)),dot(A,act(g,R))) for g in TT}
                if len(forms)<12: continue
                v=w//j; k=n2(P)//j
                print('A',A,'P',P,'R',R,'v',v,'u = %d t + %s'%(k,F(a*dot(P,R),k)),'|B|^2 = %dt^2+%dt+%d'%(n2(P),2*dot(P,R),n2(R)))
                found+=1
                if found>=4: break
            if found>=4: break
