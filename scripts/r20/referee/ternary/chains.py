import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""For each m = 7 shape: all closed-window 7-point configurations of the Thm F limit model (wall4 enumeration),
their split decomposition U = Zx + U' (Y block-diagonal 1+2), and the E0-form of the binary chain U'
(E0 positions {p,q}, y^2 forced by det(nI - u2 Y') = 1).  Also the tau-reflected configurations g -> 2u1+u3-g.
Output: set of chain invariants (p+q, pq-y^2) = (tr Y'_E0, det Y'_E0)."""
import sys
sys.path.insert(0,(_R + '/scripts/r19/ternary')); sys.path.insert(0,(_R + '/src'))
import wall4
tol=1e-9
def chain_E0(pos, u1,u2):
    e0=sorted(p for p in pos if p<=u1)
    return e0
for sh in [(6,1,5),(7,1,5),(8,1,5),(9,1,5),(10,1,5),(9,2,8),(10,2,8)]:
    u1,u2,u3=sh; n=1+u1*u2; L=2*u1+u3
    hiA=u1+1/float(wall4.cfv([u2,u3,u2,u1])); e=1/float(wall4.cfv([u2,u1]))
    inv=set(); chainsets=set(); cnt=0; nonsplit=0
    for case,gen,fn in (('A',wall4.shapes(0,u1,u1+1,-tol,hiA+tol),wall4.ptsA),('B',wall4.shapes(0,u3,u3+1,-e-tol,u3+e+tol),wall4.ptsB)):
        for Y in gen:
            p=fn(u1,u2,u3,Y)
            if len(p)<7: continue
            cnt+=1
            if not wall4.split(Y): nonsplit+=1; continue
            i=[k for k in range(3) if all(Y[k][j]==0 for j in range(3) if j!=k)][0]
            # chain points = all points minus x's point; x's point: case A: Y_ii (E0), case B: u1+Y_ii
            xp = Y[i][i] if case=='A' else u1+Y[i][i]
            ch = sorted(set(p)-{xp}) if len(set(p)-{xp})==6 else None
            chainsets.add((case,tuple(ch) if ch else None))
    # binary chain E0 forms
    forms=set()
    for case,ch in chainsets:
        for c in ([ch, tuple(sorted(L-g for g in ch))] if ch else []):
            pq=[g for g in c if g<=u1]
            if len(pq)!=2: forms.add(('bad',c)); continue
            P,Qq=pq; y2=(n-u2*P)*(n-u2*Qq)-1
            assert y2%(u2*u2)==0; y2//=u2*u2
            forms.add((P+Qq, P*Qq-y2, c))
    print(sh,"7-configs",cnt,"nonsplit",nonsplit,"chain position sets (incl. tau-reflections) and (trY',detY'):",sorted(forms),flush=True)
