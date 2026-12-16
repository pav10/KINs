import sys, json, time
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from math import isqrt
from complete import FieldData
from rqf import cf_quadratic
def sqf(D):
    r = isqrt(D)
    return r*r != D and all(D % (p*p) for p in range(2, r+1))
def stats(D):
    P, Q = (1, 2) if D % 4 == 1 else (0, 1)
    pre, per = cf_quadratic(P, Q, D)
    s = len(per)
    fd = FieldData(D)
    k = len(fd.class_reps)
    fib = {}
    for r, c in zip(fd.reps, fd.class_of):
        fib.setdefault(c, []).append(r)
    cls1 = fd.class_of[[i for i,r in enumerate(fd.reps) if r.norm()==1 and r.a==1 and r.b==0][0]]
    unit_classes = set(fd.class_of[i] for i,r in enumerate(fd.reps) if r.norm()==1)
    nonunit_in = {c: sum(1 for r in fib[c] if r.norm()!=1) for c in unit_classes}
    ok_units = all(v>0 for v in nonunit_in.values())
    cap = 2*s + (2 if s % 2 else 0)
    return dict(D=D, s=s, per=list(per), nreps=len(fd.reps), kappa=k,
                fib=sorted(len(v) for v in fib.values()),
                unit_classes=len(unit_classes), nonunit_in_unitcls=sorted(nonunit_in.values()),
                pass_units=ok_units, pass_cap=k<=cap)
if __name__ == '__main__':
    a, b, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    with open(out, 'w') as f:
        for D in range(a, b+1):
            if not sqf(D): continue
            t=time.time(); r = stats(D); r['sec']=round(time.time()-t,2)
            f.write(json.dumps(r)+'\n'); f.flush()
