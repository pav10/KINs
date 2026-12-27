import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Test Lemma 2 (r=1,n=2) and Theorem P/K (r=1): per square class, #indec mod Gamma <= 8R/ln2,
# and clusters (ratios <4 in both embeddings) <= 4.
import sys, math
sys.path.insert(0,(_R + '/src'))
from indec import indecomposables
from rqf import fundamental_unit, tp_unit, same_square_class, QF
worst=0; worstc=0; n=0
for D in range(2, int(sys.argv[1])):
    if any(D % (p*p)==0 for p in range(2,int(D**.5)+1)): continue
    eps,N = fundamental_unit(D); eta=tp_unit(D)
    R = math.log(eps.emb()[0])
    inds = indecomposables(D)
    pool = list(inds) + ([a*eta for a in inds] if N>0 else [])   # reps mod Gamma=eps^2
    classes=[]
    for x in pool:
        for c in classes:
            if same_square_class(x,c[0]): c.append(x); break
        else: classes.append([x])
    mx = max(len(c) for c in classes)
    worst = max(worst, mx/(8*R/math.log(2)))
    # cluster: unfold each class along Gamma (eps^2) in log coords
    g = 2*R
    for c in classes:
        pts=[]
        for x in c:
            e1 = x.emb()[0]; e2 = float(x.norm())/e1
            l1,l2 = math.log(e1), math.log(e2)
            for k in range(-6,7): pts.append((l1+k*g, l2-k*g))
        for p in pts:
            cnt = sum(1 for q in pts if abs(q[0]-p[0])<math.log(4)-1e-12 and abs(q[1]-p[1])<math.log(4)-1e-12)
            # clusters with p as one member: all pairwise within ln4 needed; use box of side ln4 anchored: sup over windows
        # proper: sliding window of half-open boxes [a,a+ln4) in both coords
        L=math.log(4)
        for p in pts:
            for q in pts:
                a,b=p[0],q[1]
                cnt=sum(1 for r in pts if a<=r[0]<a+L-1e-12 and b<=r[1]<b+L-1e-12)
                worstc=max(worstc,cnt)
    n+=1
print("fields",n,"max (#indec in a class mod Gamma)/(8R/ln2) =",round(worst,4),"max cluster =",worstc,"(Lemma 2 bound 4)")
