import sys, cypari2
from cert import run
pari=cypari2.Pari()
hist={}; rows=[]
for s in range(1,61):
    B=(4*s+1,4*s+1,6*s+1); D=17*sum(x*x for x in B)
    assert D==(34*s+7)**2+2
    if not pari.issquarefree(D): continue
    r=run(D,(4,1,0),B,1,full=True)
    key=(tuple(r['full_per_edge']),r['per_edge'][0]['classes'],r['full_classes']); hist[key]=hist.get(key,0)+1
    if key!=((12,12),12,24): rows.append((s,D,key))
print('F2: squarefree members s<=60:',sum(hist.values()),'hist (per-edge values, classes on E, total classes):',hist); print('non-generic:',rows)
hist={}; rows=[]
for t in range(3,121,2):
    D=100*t*t+2
    if not pari.issquarefree(D): continue
    r=run(D,(1,1,0),(1,t,7*t),1,full=True)
    key=(tuple(r['full_per_edge']),r['per_edge'][0]['classes'],r['full_classes']); hist[key]=hist.get(key,0)+1
    if key!=((12,12),12,24): rows.append((t,D,key))
print('F1: squarefree members odd t<=119 (full exact rebuild):',sum(hist.values()),'hist:',hist); print('non-generic:',rows)
