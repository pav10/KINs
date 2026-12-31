import sys; sys.set_int_max_str_digits(0)
from math import isqrt, gcd
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,X):
    L=[b]+[a,b]*r; return L[::-1]+list(X)+L
def data(a,b,c,r,X):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g; e=a*a+4*c*c
    return dict(P=P,h=h,g=g,h2=h2,A=A,l=l,e=e)
def Q(x): return pari.Qfb(*x)
def equiv(f,g):  # proper equivalence: f*g^-1 represents 1
    u=f*g**-1
    return len(pari.qfbsolve(u,1,1))>0
def formD(d,a,c):
    g,h,A,e=d['g'],d['h'],d['A'],d['e']
    if a%2==0:
        E=e//4; b0=g+a//2*h; return (E,2*b0,(b0*b0-A)//E)
    inv2=pow(2,-1,e); b0=(g+a*h*inv2)%e
    return (e,2*b0,(b0*b0-A)//e)
