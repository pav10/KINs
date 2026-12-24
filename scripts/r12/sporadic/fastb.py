import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# fast classification of admissible frames (alpha,beta,b), b != 0, in the scheme; exact final checks
import sys
sys.path.insert(0,_os.path.join(_ROOT, "scripts/r11/sporadic"))
from common import *
from rqf import same_square_class
import mpmath as mp
mp.mp.dps=400
def tp(x):  # totally positive or zero? returns 1 if >>0, 0 if zero, -1 else
    if x.a==0 and x.b==0: return 0
    return 1 if (x.a>0 and x.norm()>0) else -1
def adm(D,Pi):
    """all b != 0 (up to sign) with Pi - b^2 >> 0 ; lattice O in coordinates (b/sqrt(Pi1), b'/sqrt(Pi2)), sup norm < 1"""
    sD=mp.sqrt(D)
    P1=mp.mpf(Pi.a.numerator)/Pi.a.denominator+mp.mpf(Pi.b.numerator)/Pi.b.denominator*sD
    P2=mp.mpf(Pi.norm().numerator)/Pi.norm().denominator/P1
    s1,s2=1/mp.sqrt(P1),1/mp.sqrt(P2)
    w=omega(D); one=QF(D,1)
    def emb(x):
        a=mp.mpf(x.a.numerator)/x.a.denominator; b=mp.mpf(x.b.numerator)/x.b.denominator
        return ((a+b*sD)*s1,(a-b*sD)*s2)
    # Gauss reduction (Euclidean norm)
    u,v=one,w
    def dot(x,y): ex,ey=emb(x),emb(y); return ex[0]*ey[0]+ex[1]*ey[1]
    while True:
        if dot(u,u)>dot(v,v): u,v=v,u
        rr=dot(u,v)/dot(u,u)
        if abs(rr)<=mp.mpf('0.5000001'): break
        m=int(mp.nint(rr))
        v=v-u*m
    out=[]
    # sup norm<1 => eucl norm^2 < 2 ; coefficients bounded
    nu,nv=dot(u,u),dot(v,v)
    X=int(mp.sqrt(2/nu*4/3))+2; Y=int(mp.sqrt(2/nv*4/3))+2
    for y in range(0,Y+1):
        for x in range(-X,X+1):
            if y==0 and x<=0: continue
            b=u*x+v*y
            if tp(Pi-b*b)==1: out.append(b)
    return out
def sail(A,q,n):
    B,c0,disc,D,ok=field(A,q,n)
    g,gc,eta,v1=elems(A,q,n,D,disc); one=QF(D,1)
    if A>1:
        v=[one]
        for j in range(n): v+= [eta*pw(gc,n-j), pw(g,j+1)]
    else:
        v=[one]
        for j in range(1,n): v+= [pw(g,j), eta*pw(gc,n-j)]
    p=len(v)
    v=v+[eta*x for x in v]
    return B,D,ok,g,gc,eta,v,p
def mkname(D,g,gc,eta,n):
    names={}
    for t in range(-6,7):
        u=pw(eta,t) if t>=0 else pw(eta.conj(),-t)
        for j in range(0,3*n+3):
            x=u*pw(g,j); names[x.a,x.b]="e%d g%d"%(t,j)
            if j:
                x=u*pw(gc,j); names[x.a,x.b]="e%d g%d"%(t,-j)
    def nm(x):
        for k in range(1,200):
            for s in (1,-1):
                y=x*F(s,k)
                if (y.a,y.b) in names: return ("" if s==1 else "-")+("" if k==1 else "%d*"%k)+names[y.a,y.b]
        return "?N=%s"%x.norm()
    return nm
def frames(A,q,n,allpairs=False):
    B,D,ok,g,gc,eta,v,p=sail(A,q,n)
    P=2*p; nm=mkname(D,g,gc,eta,n)
    cls=[QF(D,1),g,eta,eta*g]; cn=['1','g','e','eg']
    def cl(x):
        for i,c in enumerate(cls):
            if same_square_class(x,c): return cn[i]
        return '?'
    C=[cl(x) for x in v]
    res=[]
    for i in range(P):
        if v[i].norm()==1: continue
        for j in range(i+1,P):
            if v[j].norm()==1: continue
            if C[i]==C[j] and not allpairs: continue
            for b in adm(D,v[i]*v[j]):
                d=v[i]*v[j]-b*b
                res.append((i,j,b,d))
    return dict(B=B,D=D,ok=ok,v=v,P=P,C=C,nm=nm,cl=cl,res=res,g=g,gc=gc,eta=eta)
if __name__=='__main__':
    for x in sys.argv[1:]:
        A,q,n=map(int,x.split(','))
        r=frames(A,q,n); nm=r['nm']; v=r['v']; C=r['C']
        print("A,q,n=",A,q,n,"B",r['B'],"D",r['D'],r['ok'],"P",r['P'])
        print(" sail:"," | ".join("%d:%s[%s]"%(i,nm(v[i]),C[i]) for i in range(r['P'])))
        for i,j,b,d in r['res']:
            print("  v%d=%s v%d=%s (%s,%s) b=%s d=%s cl(d)=%s"%(i,nm(v[i]),j,nm(v[j]),C[i],C[j],nm(b),nm(d),r['cl'](d)))
