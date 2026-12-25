import sys, time; sys.path.insert(0,'.')
from olib import *
from flist import cf_period
a, i, m = 9, 1, 3
r=1
for V in (10,11):
    P = [a]*(2*r+1)+[V,V]+[a]*(2*r+1)
    h,g,h2,t0 = tvals_any(P)
    for k in range(0,8):
        t = t0 + k*h
        if t % 2 == 0: continue
        D,y,n0,beta = sail(P,t)
        if not sqfree(D): continue
        cf = cf_period(D)
        X=[[i,m],[m,a-i]]
        G = frame_gram(beta, r+2, X)
        t1=time.time(); cl, pe = classes(D, G)
        print("V",V,"k",k,"D",D,"s",len(cf),"Ndet",det2(G).norm(),"classes",len(cl),"pe",pe, round(time.time()-t1,1))
        break
