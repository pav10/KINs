import sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from math import isqrt, gcd
from scan_sq import cf, sqf
def Nmat(c):
    x,y,z,w=1,0,0,1
    for a in c:
        x,y,z,w = x*a+y, x, z*a+w, z
    return x,y,z,w
def family(c, tmax=20, tmin=0):
    x,y,z,w = Nmat(c); assert y==z
    out=[]
    # m*y + w = 0 mod x
    m0 = (-w*pow(y,-1,x))%x if x>1 else 0
    for t in range(tmin, tmax):
        m = m0 + x*t
        if m%2==0 or m<=max(c): continue
        D = m*m + 4*((m*y+w)//x)
        if isqrt(D)**2==D: continue
        us,Qs,Q0 = cf(D)
        if us[:-1]!=list(c) or us[-1]!=m: continue
        vn=[Qs[k]//Q0 for k in range(1,len(us)-1,2)]
        out.append((t,m,D,vn))
    return out
if __name__=='__main__':
    c=eval(sys.argv[1])
    for r in family(c, int(sys.argv[2])): print(r, sqf(r[2]))
