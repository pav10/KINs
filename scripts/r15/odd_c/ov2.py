import sys; sys.path.insert(0,'.')
from olib import *
from fractions import Fraction as Fr
for (U,a,r,k,X) in [(2,1,1,3,[[0,1],[1,1]]),(2,1,1,4,[[0,1],[1,1]]),(5,4,1,1,[[1,2],[2,3]]),(2,1,2,1,[[0,1],[1,1]]),(10,9,1,1,[[1,3],[3,8]])]:
    P=[U]+[a]*(2*r+1)+[U]; h,g,h2,t0=tvals_any(P); t=t0+k*h
    D,y,n0,beta=sail(P,t); G=frame_gram(beta,1,X); d=det2(G); eps=beta(len(P))
    q=d/eps
    print((U,a,r,k),"D",D,"J",Fr((U*U-a*U-1)*t+2*U-a,h),"det/eps",q.a,q.b)
