# independent check: brute force Q over small coefficient vectors of M, collect values alpha0 + k*mu
import sys, itertools; sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from rqf import QF; from fractions import Fraction as F
def P(s,D):
    s=s.strip('()'); a,b=s.split('+',1) if not s.startswith('-') else ('-'+s[1:].split('+',1)[0], s[1:].split('+',1)[1])
    return QF(D,F(a),F(b.replace('*sqrt%d'%D,'')))
def check(D,G,basis,alpha0,mu,R=5):
    hits={}
    for c in itertools.product(range(-R,R+1),repeat=4):
        if c<=tuple(-x for x in c): continue
        x=[sum((basis[j][i]*c[j] for j in range(4)),QF(D,0)) for i in range(2)]
        q=x[0]*x[0]*G[0][0]+x[0]*x[1]*G[0][1]*2+x[1]*x[1]*G[1][1]
        d=q-alpha0
        # d = k*mu ?
        k=(d*mu.conj()).a/(mu*mu.conj()).a if False else None
        r=d/mu
        if r.b==0 and r.a.denominator==1: hits.setdefault(int(r.a),[]).append(c)
    return hits
