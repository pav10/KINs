import sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from rqf import cf_quadratic
def sqf(D):
    r=int(D**.5); return r*r!=D and all(D%(p*p) for p in range(2,r+1))
def per(D):
    P,Q=(1,2) if D%4==1 else (0,1)
    return len(cf_quadratic(P,Q,D)[1])
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); ss=set(map(int,sys.argv[3:]))
    print(' '.join(str(D) for D in range(lo,hi+1) if sqf(D) and per(D) in ss))
