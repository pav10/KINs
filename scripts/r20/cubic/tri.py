# find unit triangles (1,u,w), u,w totally positive units in Z[rho] (simplest cubic), with
# delta in O^vee (Tr(delta*basis) integral), Tr(delta*vertex)=r, delta totally positive
import sys, itertools
from fractions import Fraction as Fr
a=int(sys.argv[1])
# arithmetic in Z[x]/(x^3 - a x^2 - (a+3) x - 1): rho^3 = a rho^2 + (a+3) rho + 1
def mul(p,q):
    r=[0]*5
    for i in range(3):
        for j in range(3): r[i+j]+=p[i]*q[j]
    for k in (4,3):
        c=r[k]; r[k]=0
        r[k-1]+=a*c; r[k-2]+=(a+3)*c; r[k-3]+=c
    return r[:3]
rho=[0,1,0]; rho1=[1,1,0]
# inverses: rho^{-1} = rho^2 - a rho - (a+3); (rho+1)^{-1}: N(rho+1)=-f(-1)... compute via powers
rinv=[-(a+3),-a,1]
assert mul(rho,rinv)==[1,0,0]
# (rho+1)^{-1}: solve
import numpy as np
def matof(p):
    cols=[mul(p,e) for e in ([1,0,0],[0,1,0],[0,0,1])]
    return [[cols[j][i] for j in range(3)] for i in range(3)]
def inv(p):
    from sympy import Matrix
    M=Matrix(matof(p)); s=M.inv()*Matrix([1,0,0]); return [int(x) for x in s]
r1inv=inv(rho1)
def pw(p,pinv,k):
    out=[1,0,0]
    for _ in range(abs(k)): out=mul(out,p if k>0 else pinv)
    return out
units={}
for i in range(-3,4):
    for j in range(-3,4):
        u=mul(pw(rho,rinv,2*i),pw(rho1,r1inv,2*j)); units[(2*i,2*j)]=u
# trace form: Tr(rho^k)
import numpy as np
roots=np.roots([1,-a,-(a+3),-1]).real
def emb(p): return [p[0]+p[1]*t+p[2]*t*t for t in roots]
tr=[3, a, a*a+2*(a+3)]  # Tr 1, Tr rho, Tr rho^2 = s1^2-2 s2, s1=a, s2=-(a+3)
def Tr(p): # exact via power sums
    # need Tr rho^k up to 4
    s=[3,a,a*a+2*(a+3)]
    s3=a*s[2]+(a+3)*s[1]+3; s4=a*s3+(a+3)*s[2]+s[1]
    S=s+[s3,s4]
    return p[0]*S[0]+p[1]*S[1]+p[2]*S[2]
from sympy import Matrix, Rational
# delta represented by functional phi(x)=Tr(delta x), phi linear on Z^3 coords: phi = (c0,c1,c2), phi(p)=sum c_i p_i
# delta in O^vee <=> c integral.  delta tp <=> phi>0 on ... check via delta = dual
res=[]
keys=list(units)
for k1,k2 in itertools.combinations(keys,2):
    if (0,0) in (k1,k2): continue
    V=[[1,0,0],units[k1],units[k2]]
    M=Matrix(V)
    if M.det()==0: continue
    for r in (1,2):
        c=M.solve(Matrix([r,r,r]))
        if all(x.q==1 for x in c):
            c=[int(x) for x in c]
            # supporting check: phi >= r on many small tp elements? check phi>0 on all units list and on tp small elems
            ok=all(sum(ci*ui for ci,ui in zip(c,u))>=r for u in units.values())
            if ok: res.append((r,k1,k2,c,abs(M.det())))
for x in res: print(x)
