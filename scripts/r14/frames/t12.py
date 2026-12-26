# Theorem A check: a=9, i=1, X=[[1,3],[3,8]], U in {10,11} with h odd, generic (non-unimodular) members
from diag import *
from frame import frameG
from lattice import exact_sq_classes
from flist import cf_period
import json
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
for r in range(1,9):
  for U in (10,11):
    P=runP(U,9,9,r); h,g,h2,t0=tvals(P)
    if h%2==0: continue
    found=0
    for k in range(1,200):
        t=t0+k*h
        if t%2==0: continue
        D,y,n0=yfield(P,t)
        if not sqfree(D) or cf_period(D)[:-1]!=P: continue
        d=run_data(P,t); G=frameG(d,1,8,3)
        assert G[0][0].is_tot_pos() and (G[0][0]*G[1][1]-G[0][1]*G[0][1]).is_tot_pos()
        cl,pe=exact_sq_classes(D,G,basisK(D))
        rec=dict(r=r,s=2*r+4,U=U,k=k,D=D,Ndet=int((G[0][0]*G[1][1]-G[0][1]*G[0][1]).norm()),classes=len(cl),per_edge=pe)
        open('thmA_check.jsonl','a').write(json.dumps(rec)+'\n')
        print(rec,flush=True); found+=1
        if found>=3: break
