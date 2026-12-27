import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys; sys.path.insert(0,(_R + '/src'))
from complete import complete_S
D=int(sys.argv[1]); r=complete_S(D,free_too=False)
print(D,{k:v for k,v in r.items() if k in ('S','best','S2','s','time') or 'S' in str(k)},flush=True)
