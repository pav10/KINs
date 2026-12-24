"""Criterion (*) for s=4: exists interior x, m>=0 with d = N(1+x mu) - m^2 > 0, d in Q' Q^2 or Q' D Q^2,
and N(1+x mu) not in {1, D, Q', Q'D} Q^2."""
import sys, json
sys.path.insert(0,'.')
from edgemodel import field
from math import isqrt
def sqf(n):
    r=1; p=2
    while p*p<=n:
        e=0
        while n%p==0: n//=p; e+=1
        if e%2: r*=p
        p+=1
    return r*n
def star(D, interior=True, need_distinct=True):
    fld=field(D); e=fld['edges'][0]; u=e['u']
    Ns=[int((e['al']+x*e['mu']).norm()) for x in range(u+1)]
    Qp=max(Ns[0],Ns[-1]); assert min(Ns[0],Ns[-1])==1
    Ds=sqf(D)
    good={sqf(Qp), sqf(Qp*Ds)}
    bad={1, Ds, sqf(Qp), sqf(Qp*Ds)}
    sols=[]
    for x in range(1,u) if interior else range(u+1):
        n=Ns[x]
        if need_distinct and sqf(n) in bad: continue
        for m in range(0, isqrt(n)+1):
            d=n-m*m
            if d>0 and sqf(d) in good: sols.append((x,m,d))
    return sols, Qp, Ns
if __name__=='__main__':
    EX={json.loads(l)['D']:json.loads(l) for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r12", "s4_exact.jsonl"))}
    from collections import Counter
    c=Counter()
    for D in sorted(EX):
        sols,Qp,Ns=star(D)
        e=EX[D]
        c[(bool(sols), e['S1'])]+=1
        if bool(sols)!=(e['S1']==4): print(D,e,'star',sols[:3],'Qp',Qp,Ns)
    print(c)
