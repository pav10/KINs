import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r19/ternary')); sys.path.insert(0,(_R + '/src'))
import wall4
for sh in [(6,1,5),(8,1,5),(10,1,5),(9,2,8),(10,2,8)]:
    mc,mh,nb,ns=wall4.scan(*sh)
    import collections
    print(sh,mc,mh,nb,len(ns))
