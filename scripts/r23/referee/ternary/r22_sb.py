import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
_R=(_R + '')
import sys
R=(_R + ''); sys.path.insert(0,R+'/src'); sys.path.insert(0,R+'/scripts/r18/ternary')
from run3 import edges_raw
def K(*a):
    p,q=1,0
    for x in a: p,q=p*x+q,p
    return p
def sb(D):
    s,E=edges_raw(D); u1,u3=E[0][2],E[1][2]
    # angle u2 from CF: recover via sqrt D CF
    return s,E
if __name__=="__main__":
    D=int(sys.argv[1]); u1,u2,u3=map(int,sys.argv[2:5])
    s,E=edges_raw(D)
    Q0=-E[0][1].norm(); Q1=-E[1][1].norm()
    print("SB", K(u1,u2,u3,u2)<Q0 and 1+u1*u2<Q1, K(u1,u2,u3,u2),Q0,1+u1*u2,Q1)
