import sys
from math import isqrt
def cf(D):
    a0=isqrt(D); m,d,a=0,1,a0; out=[a0]
    while True:
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; out.append(a)
        if a==2*a0: return out
for D in map(int,sys.argv[1:]): 
    c=cf(D); print(D, D%4, len(c)-1, c if len(c)<15 else c[:15])
