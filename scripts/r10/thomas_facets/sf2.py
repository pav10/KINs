import sys
sys.path.insert(0,__import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))
from sails.compute import compute_field
from fractions import Fraction as Fr
import numpy as np
def mul(x,y,a):
    b=2*a+3; # rho^3 = (a+b) rho^2 - ab rho + 1
    p=[0]*5
    for i in range(3):
        for j in range(3): p[i+j]+=x[i]*y[j]
    for k in (4,3):
        c=p[k]; p[k]=0
        p[k-1]+=c*(a+b); p[k-2]+=-a*b*c; p[k-3]+=c
    return p[:3]
for a in map(int,sys.argv[1:]):
    b=2*a+3
    res=compute_field([-1,a*b,-(a+b),1],tp_only=True)
    O=res.orthants[0]
    rows=res.facet_rows(O)
    # units: rho, A=(a-rho)^2, rinv
    rho=[0,1,0]; A=mul([a,-1,0],[a,-1,0],a); rinv=[a*b,-(a+b),1]
    # enumerate small words rho^i A^j, find matches to vertices
    tab={}
    for i in range(-4,5):
        for j in range(-4,5):
            x=[1,0,0]
            for _ in range(abs(i)): x=mul(x, rho if i>0 else rinv,a)
            Ai=mul([a,-1,0],[0,0,0],a)
            # inverse of (a-rho): (a-rho)^{-1} = -(rho)(rho-b)  since rho(rho-a)(rho-b)=1
            ainv=mul([0,1,0],[b,-1,0],a)   # rho*(b-rho)  = 1/(a-rho)? check
            for _ in range(abs(j)): x=mul(mul(x, A if j>0 else ainv,a), [1,0,0] if j>0 else ainv,a)
            tab[tuple(x)]=(i,j)
    assert mul([a,-1,0],ainv,a)==[1,0,0]
    print("a",a)
    for verts,d,vol in rows:
        print(" d",d,"vol",vol,[tab.get(tuple(int(c) for c in v),v) for v in verts])
