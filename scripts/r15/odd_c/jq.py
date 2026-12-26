import sys; sys.path.insert(0,'.')
from olib import tvals_any
from fractions import Fraction as Fr
for (U,a) in [(10,9),(11,9),(12,9),(5,4),(6,4),(13,12),(9,8)]:
    dU=U*U-a*U-1
    sq=set((j*j)%dU for j in range(dU))
    row=[]
    for r in range(1,13):
        P=[U]+[a]*(2*r+1)+[U]; h,g,h2,t0=tvals_any(P)
        J0=Fr(dU*t0+2*U-a,h); assert J0.denominator==1
        row.append((int(J0)%dU, int(J0)%dU in sq, h%2))
    print((U,a),"dU",dU,row)
