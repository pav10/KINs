import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys; sys.path.insert(0,_R+'/scripts/r17/cubic')
import brute
from cert import lucas
F=lucas(30)
for m,ks in ((29,(13,14,15,-14,-15)),(17,(7,8,9,-8,-9))):
    v,u=F[m],F[m-1]; n=v*(v-u)
    print(m,[(k,brute.count(n,1,u,v,k,F)) for k in ks],flush=True)
