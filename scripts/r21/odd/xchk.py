import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys; sys.path.insert(0,(_R + '/scripts/r16/odd'))
sys.set_int_max_str_digits(0)
from red import points, shape
import pellsolve
for (a,b,c,r,V) in [(9,9,1,0,10),(9,9,1,0,11),(9,9,1,0,12),(9,9,1,0,13),(9,9,1,0,14),(9,9,1,0,15),(4,4,1,1,7)]:
    info,f=points(a,b,c,r,V,[])
    P=shape(a,b,c,r,V,[])
    ps=pellsolve.solve(P,a,c,maxsol=10,iters=30)
    fo=sorted(t for t in f if t%2==1)
    pt=sorted(t for k,t,j in ps)
    lim=min(max(pt) if pt else 0, max(fo) if fo else 0)
    print((a,b,c,r,V), [len(str(t)) for t in fo[:5]], [len(str(t)) for t in pt[:5]], 'agree<=lim:', [t for t in fo if t<=lim]==[t for t in pt if t<=lim])
