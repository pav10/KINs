import sys; sys.path.insert(0,'.')
from olib import *
# P = (a^{2r+1}, V, V, a^{2r+1}); run1 edges j=r+1..2r+2 (near flank u=V at j=r+1)
a, i, m = 9, 1, 3
for r in (1,2):
  for V in (10,11,12):
    P = [a]*(2*r+1)+[V,V]+[a]*(2*r+1)
    h,g,h2,t0 = tvals_any(P)
    print("r",r,"V",V,"h",h,"t0",t0)
    for k in range(0,6):
        t = t0 + k*h
        if t % 2 == 0: continue
        D,y,n0,beta = sail(P,t)
        X=[[i,m],[m,a-i]]
        G = frame_gram(beta, r+2, X)
        d = det2(G)
        print("  k",k,"t",t,"D",D,"totpos",d.is_tot_pos(),"Ndet",d.norm())
