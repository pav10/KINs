"""D with sqrt D = [a0; pal, 2a0] for a palindrome pal (fixed-shape family)."""
import sys
from math import isqrt
from sq6 import cfper
from srch1h import sqf
def mats(pal):
    A,B,C,E=1,0,0,1
    for u in pal:
        A,B,C,E=A*u+B,A,C*u+E,C
    return A,B,C,E
def members(pal,a0max,need=5,a0min=1):
    A,B,C,E=mats(pal); assert B==C
    out=[]
    for a0 in range(a0min,a0max):
        if (2*B*a0+E)%A: continue
        D=a0*a0+(2*B*a0+E)//A
        if D%4 in (0,1) or not sqf(D): continue
        Cf=cfper(D,len(pal)+1)
        if Cf and Cf[1:-1]==list(pal): out.append((a0,D))
        if len(out)>=need: break
    return out
if __name__=="__main__":
    pal=eval(sys.argv[1]); print(members(pal,int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]) if len(sys.argv)>4 else 1))
