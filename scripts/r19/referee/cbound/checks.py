import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import json, math, random, itertools
CB=(_R + '/scripts/r19/cbound/')
# Lemma 0 Monte Carlo, n=3,4,5: vol_H{osc<=1} = sqrt(n)
for n in (3,4,5):
    random.seed(1); N=400000; hit=0; box=1.0
    # sample S={y in R^{n-1}: max(0,y)-min(0,y)<=1} inside [-1,1]^{n-1}
    for _ in range(N):
        y=[random.uniform(-1,1) for _ in range(n-1)]
        if max(0,*y)-min(0,*y)<=1: hit+=1
    volS=hit/N*2**(n-1)
    print("Lemma0 n=%d vol(S)=%.4f (claim %d), vol_H=%.4f (claim sqrt n=%.4f)"%(n,volS,n,volS/math.sqrt(n),math.sqrt(n)))
# constants
l2=math.log(2)
C=lambda n,r:(3**(n*r)-1)*2**(n-2)/l2**(n-1)
print("C(3,2)=%.2f C(4,2)=%.1f C(2,2)=%.2f (80/ln2=%.2f) C(3,1)=%.3f"%(C(3,2),C(4,2),C(2,2),80/l2,C(3,1)))
# covol_H(L(O^x)) = sqrt(n) R check: random 'unit lattice' in H, n=3
import numpy as np
for n in (3,4):
    B=np.random.randn(n-1,n); B-=B.mean(axis=1,keepdims=True)
    R=abs(np.linalg.det(B[:, :n-1])); G=B@B.T; cov=math.sqrt(np.linalg.det(G))
    print("n=%d covol_H/R = %.6f, sqrt n = %.6f"%(n,cov/R,math.sqrt(n)))
# R ratio in Cor R and kappa stats
rows=[json.loads(l) for l in open(CB+'kappa_all.jsonl')]
print("fields",len(rows))
f=lambda d:math.sqrt(d)*(1+.5*math.log(d))**2*(.5*math.log(d))**2
print("max R/[sqrt d(1+½log d)^2(½log d)^2] = %.5f"%max(r['R']/f(r['disc']) for r in rows))
print("max kappa/sqrt d = %.3f at"%max(r['kappa']/math.sqrt(r['disc']) for r in rows), max(rows,key=lambda r:r['kappa']/math.sqrt(r['disc']))['disc'])
for lim in (2000,5000,10000,20001):
    s=[r['kappa']/math.sqrt(r['disc']) for r in rows if r['disc']<lim]; print(" mean kappa/sqrt d, d<%d: %.3f"%(lim,sum(s)/len(s)))
print("max kappa/(sqrt d (1+½log d)^2)=%.4f"%max(r['kappa']/(math.sqrt(r['disc'])*(1+.5*math.log(r['disc']))**2) for r in rows))
print("mean kappa/iota=%.3f; max kappa/F=%.2f; any kappa>4iota:"%(sum(r['kappa']/r['iota'] for r in rows)/len(rows), max(r['kappa']/r['F'] for r in rows)), any(r['kappa']>4*r['iota'] for r in rows))
# Theorem K consistency: iota <= C(3,1) R kappa
print("max iota/(C31 R kappa) = %.4f"%max(r['iota']/(C(3,1)*r['R']*r['kappa']) for r in rows))
# simplest: KT formula, Reg(G) bound
srows=[json.loads(l) for l in open(CB+'kappa_simplest.jsonl')]
bad=[];
for r in srows:
    a=int(r['label'].split('_a')[1]); KT=(a+1)*(a+2)//2+2
    if r['iota']!=KT: bad.append((a,r['iota'],KT))
    if r['disc']!=(a*a+3*a+9)**2: bad.append(('disc',a))
    if a>=1 and r['R']>math.log(a+2)**2+1: bad.append(('R',a,r['R']))
print("simplest rows",len(srows),"KT/disc/R mismatches:",bad)
print("kappa/iota range simplest: %.3f..%.3f"%(min(r['kappa']/r['iota'] for r in srows),max(r['kappa']/r['iota'] for r in srows)))
print("last kappa/sqrt d:", [(r['label'],round(r['kappa']/math.sqrt(r['disc']),3)) for r in srows[-3:]])
print("a with kappa<iota:",[ (r['label'],r['iota']-r['kappa']) for r in srows if r['kappa']<r['iota']][:12])
fr=[json.loads(l) for l in open(CB+'ftest_all.jsonl')]
print("ftest rows",len(fr),"min N(delta)d=",min(r['minNdelta_d'] for r in fr),"max r_F",max(r['maxr'] for r in fr))
