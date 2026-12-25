from lib import *
import sys
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
for (U,a,b) in [(5,4,4),(6,4,4),(7,6,6),(3,2,2),(3,1,1),(2,1,1)]:
  for r in [1,2,3]:
    P=runP(U,a,b,r); h,g,h2,t0=tvals(P)
    out=[]
    for k in range(0,4):
        t=t0+k*h
        if t<1: continue
        d=run_data(P,t)
        out.append((t,d['det'].norm(), d['det'].is_tot_pos()))
    print((U,a,b),r,'h',h,out)
