import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys,time
sys.path.insert(0,_R+'/scripts/r12/s34')
from unimod import *
for D in [24701, 35113]:
    t=time.time(); r=run(D); print(D, r['s'], r['Suni'], r['n'], time.time()-t, r['wit'])
