import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
P=eval(sys.argv[1]); S,best,allres=G2(P,KU=0)
seen={}
for nl,nu,j,X,hits in allres:
    key=tuple(sorted(set((h[1]) for h in hits)))
    if nl>=int(sys.argv[2]):
        if key not in seen or seen[key][0]<nl: seen[key]=(nl,j,X)
for k,v in sorted(seen.items(),key=lambda kv:-kv[1][0])[:15]: print(k,v)
