import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, itertools
sys.path.insert(0,(_R + '/scripts/r18/ternary')); sys.path.insert(0,(_R + '/src'))
from run3 import edges_raw, shapes
from rqf import QF
D=int(sys.argv[1]); s,E=edges_raw(D)
for kk in range(s//2):
    al,mu,u=E[kk]; fls=set(tuple(map(tuple,Y)) for Y in shapes(al,mu,u)); R=u+3; exs=set(); z=QF(D,0,0)
    for d in itertools.combinations(range(0,u+1),3):
        for y12 in range(0,R+1):
            for y13 in range(0,R+1):
                for y23 in range(-R,R+1):
                    Y=[[d[0],y12,y13],[y12,d[1],y23],[y13,y23,d[2]]]
                    G=[[al*(1 if i==j else 0)+mu*Y[i][j]+z for j in range(3)] for i in range(3)]
                    m2=G[0][0]*G[1][1]-G[0][1]*G[1][0]
                    m3=(G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0]))
                    if G[0][0].is_tot_pos() and m2.is_tot_pos() and m3.is_tot_pos(): exs.add(tuple(map(tuple,Y)))
    print("D",D,"edge",kk,"u",u,"float",len(fls),"exact",len(exs),"equal",fls==exs,flush=True)
