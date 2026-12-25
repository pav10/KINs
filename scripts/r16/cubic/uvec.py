import numpy as np, itertools, mpmath as mp
mp.mp.dps=40
def roots(n,a=1,t=1,c1=1,c0=0):
    # n(x^2-ax-1)(x-t)+c1 x+c0
    co=[n, -n*(a+t), n*(a*t-1)+c1, n*t+c0]
    r=sorted([float(mp.re(z)) for z in mp.polyroots(co,maxsteps=500,extraprec=300)])
    return np.array(r)
