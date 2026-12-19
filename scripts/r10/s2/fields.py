import sys; sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from math import isqrt
from rqf import cf_quadratic
def sqf(D):
    r=isqrt(D)
    if r*r==D: return False
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+=1
    return True
def s2fields(Dmax):
    out=[]
    for D in range(2,Dmax+1):
        if not sqf(D): continue
        P,Q=(1,2) if D%4==1 else (0,1)
        pre,per=cf_quadratic(P,Q,D)
        if len(per)==2: out.append((D,pre,per))
    return out
if __name__=='__main__':
    for D,pre,per in s2fields(int(sys.argv[1])): print(D,pre,per)
