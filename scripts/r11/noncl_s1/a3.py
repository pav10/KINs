"""A3 = D3 configurations on the unit edge (s=1): six roots e_i +- e_j (e_i orthonormal for b, in A3^#),
2B(e_i,e_j) = delta_ij + eps N_ij.  N = (1/2) * [[T1,A12,A13],[A12,T2,A23],[A13,A23,T3]], integers with
  T_i = T_j mod 2,  A_ij = (T_i+T_j)/2 mod 2   (<=> b_X even on roots; b_X integral on D3 is then checked),
  I + eps N totally PSD of rank <= 2  <=>  char poly of N = (x^2-mx-1)(x-r), 0<=r<=m, r = tr N - m.
values j = (T_i + T_j +- 2 A_ij)/4.  Complete search (early exit at `stop` classes)."""
import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix"))
from math import isqrt
from fast import class_ids, valid
F3=[(1,1,0),(1,-1,0),(0,1,1)]
def integral_ok(T,A):
    N2=[[T[0],A[0],A[1]],[A[0],T[1],A[2]],[A[1],A[2],T[2]]]   # = 2N
    for i in range(3):
        for j in range(i,3):
            v=sum(F3[i][k]*N2[k][l]*F3[j][l] for k in range(3) for l in range(3))   # = 2 b_X(f_i,f_j)
            if v%2 or (i==j and v%4): return False
    return True
def search(m, ids, stop=6):
    maxR=4*(3*m*m+10)
    two={}
    for b in range(0,isqrt(maxR)+1):
        for c in range(0,isqrt(maxR-b*b)+1):
            two.setdefault(b*b+c*c,[]).append((b,c))
    best=(0,0,None); nsol=0
    for T1 in range(0,2*m+1):
        for T2 in range(T1,2*m+1,2):
            for T3 in range(T2,2*m+1,2):
                S=T1+T2+T3; r2=S-2*m              # r2 = 2r
                if r2<0 or r2>2*m: continue
                R4=T1*T2+T1*T3+T2*T3-2*m*r2+4      # = A12^2+A13^2+A23^2
                if R4<0: continue
                pa=((T1+T2)//2)%2; ra=isqrt(R4)
                for a in range(-ra,ra+1):
                    if (a-pa)%2: continue
                    for (b0,c0) in two.get(R4-a*a,()):
                        for b in {b0,-b0}:
                            if (b-(T1+T3)//2)%2: continue
                            for c in {c0,-c0}:
                                if (c-(T2+T3)//2)%2: continue
                                if T1*T2*T3+2*a*b*c-T1*c*c-T2*b*b-T3*a*a!=-4*r2: continue
                                if not integral_ok((T1,T2,T3),(a,b,c)): continue
                                nsol+=1
                                J=[(T1+T2+2*a)//4,(T1+T2-2*a)//4,(T1+T3+2*b)//4,(T1+T3-2*b)//4,(T2+T3+2*c)//4,(T2+T3-2*c)//4]
                                assert all(0<=j<=m for j in J),(m,T1,T2,T3,a,b,c)
                                nc=len({ids[j] for j in J}); nv=len(set(J))
                                if (nc,nv)>best[:2]:
                                    best=(nc,nv,dict(T=(T1,T2,T3),A=(a,b,c),r2=r2,J=sorted(J)))
                                    if nc>=stop: return best,nsol,False
    return best,nsol,True
if __name__=='__main__':
    stop=int(sys.argv[3]) if len(sys.argv)>3 else 6
    for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
        if not valid(m): continue
        t0=time.time(); ids=class_ids(m); best,nsol,complete=search(m,ids,stop)
        print(json.dumps(dict(m=m,D=(m*m+4 if m%2 else (m*m+4)//4),classes=best[0],values=best[1],w=best[2],nsol=nsol,complete=complete,sec=round(time.time()-t0,1))),flush=True)
