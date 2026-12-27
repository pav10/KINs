import os as _os
# identities: J0 = U^{-(2r+2)} mod c1 ; e_i != 0 ; Z = 0 (det = J eps); per family
import sys; sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals
from ov import runP
bad=0
for a in range(1,16):
  for U in range(a+1,a+8):
    for r in range(0,8):
      P=runP(U,a,r); h,g,h2,t0=tvals(P); c1=U*U-a*U-1
      J0=(c1*t0+2*U-a)//h; assert (c1*t0+2*U-a)%h==0
      if c1>1:
        if (J0*pow(U,2*r+2,c1)-1)%c1: bad+=1; print('J0',a,U,r)
      n0=(t0*g+h2)//h
      Z=c1*n0+1-g*J0
      if Z: bad+=1; print('Z',a,U,r,Z)
      e1=h*(2*U-a)-c1*(2*g-2); e2=h*(2*U-a)-c1*(2*g+2)
      if e1==0 or e2==0: bad+=1; print('e',a,U,r)
print('bad',bad)
