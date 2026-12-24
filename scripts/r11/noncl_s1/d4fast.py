"""D4 on the unit edge, m even (D = m^2/4+1 = 2 mod 4): structures <-> pairs of primitive a,b in Z^3 with |a|^2|b|^2 = D
(Theorem N5; no congruence condition).  J = { m/2 - a.rho(b) : rho in T }, T = 12 rotations (cyclic perms, even sign changes)."""
import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix"))
from quat import reps3
from fast import class_ids, valid
SG=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def orbit(b):
    out=[]
    for k in range(3):
        c=(b[k],b[(k+1)%3],b[(k+2)%3])
        for s in SG: out.append((s[0]*c[0],s[1]*c[1],s[2]*c[2]))
    return out
def run(m):
    assert m%2==0
    D=(m*m+4)//4; ids=class_ids(m); h=m//2
    best=(0,0,None); hist={}; n=0
    for d1 in range(1,D+1):
        if D%d1: continue
        RA=[a for a in reps3(d1) if a[0]>=a[1]>=a[2]>=0]; RB=reps3(D//d1)
        for a in RA:
            for b in RB:
                n+=1
                J=[h-(a[0]*c[0]+a[1]*c[1]+a[2]*c[2]) for c in orbit(b)]
                nv=len(set(J)); nc=len({ids[j] for j in J})
                hist[(nv,nc)]=hist.get((nv,nc),0)+1
                if (nc,nv)>best[:2]: best=(nc,nv,dict(a=a,b=b,J=sorted(J)))
    return dict(m=m,D=D,kappa=len(set(ids)),npairs=n,classes=best[0],values=best[1],w=best[2],hist={str(k):v for k,v in sorted(hist.items())})
if __name__=='__main__':
    for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
        if not valid(m) or m%2: continue
        t0=time.time(); r=run(m); r['sec']=round(time.time()-t0,1); print(json.dumps(r),flush=True)
