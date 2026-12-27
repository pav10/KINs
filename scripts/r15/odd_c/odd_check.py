# Odd periods: t-flanked run lattices. (i) N(det) = (n0-c^2)^2 + a(t-a)(n0-c^2) - c^2(t-a)^2 ; (ii) classes = 2(r+2)
import sys, json; sys.path.insert(0,'.')
from olib import *
from indep_c import certify, sqfree_proven
from math import isqrt
from flist import cf_period
out=open('odd_records.jsonl','w')
for (a,b,c,i,V0) in [(9,9,1,1,10),(8,2,2,1,9)]:
  bc=b*c; m=isqrt(1+i*(bc-i)); assert m*m==1+i*(bc-i)
  S=[[i,m],[m,bc-i]]; X=[[c*i,c*m],[c*m,c*(bc-i)]]
  for r in (1,2,3):
    for V in (V0,V0+1,V0+2):
      # P = (b,a,...,b? ) : run1 = (V, b, a, b, ..., a, b, t): P ends with (V, b,(a,b)^r) ; palindrome start (b,a)^r b, V
      L=[b]+[a,b]*r          # = (b,a,b,...,b) length 2r+1
      P=L[::-1]+[V,V]+L      # P = (L^rev, V, V, L)  -- even length
      assert P==P[::-1] and len(P)%2==0
      h,g,h2,t0=tvals_any(P)
      got=0
      for k in range(0,40):
        t=t0+k*h
        if t%2==0 or t<=V: continue
        D,y,n0,beta=sail(P,t)
        n=len(P); cidx=n//2; j0=cidx-r       # run-1 edges j0-1 (near flank, u=V) .. cidx (unit edge)
        assert beta(2*(j0-1)+1-1+0) is not None
        G=frame_gram(beta,j0,X)
        d=det2(G); x_=n0-c*c; z_=t-a
        assert d.norm()==x_*x_+a*z_*x_-c*c*z_*z_, "Ndet formula"
        if not sqfree(D): continue
        cl,pe=classes(D,G)
        res=certify(P,t,j0,X,S,1,r,n+1,False)
        rec=dict(a=a,b=b,c=c,r=r,V=V,s=n+1,t=t,D=str(D),Ndet=int(d.norm()),classes_R1=len(cl),per_edge=pe,indep=res['classes'],indep_values=res['values'],s_ok=res['s_ok'])
        print(rec,flush=True); out.write(json.dumps(rec)+"\n"); got+=1
        if got>=2: break
