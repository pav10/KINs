"""Three consecutive edges E0,E1,E2 with 3-frames in ONE Z-lattice U: in the basis where T_{E1}|U = I,
T_{E0}|U = I + a Z, T_{E2}|U = (1 + b a') I - a' Z  (a = angle before E1, a' = angle after, b = length of E1),
Z integral symmetric with spectrum in (-1/a, b + 1/a')  (positivity, necessary).  Search Z with both dets = 1."""
import itertools, sys
import numpy as np
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
amax,bmax=int(sys.argv[1]),int(sys.argv[2])
for a in range(1,amax+1):
  for ap in range(1,amax+1):
    for b in range(1,bmax+1):
      lo,hi=-1.0/a, b+1.0/(ap+1.0/(b+1.0/a))
      R=b+1; sols=0; ex=None
      for d in itertools.product(range(0,b+1),repeat=3):
        if not (d[0]<=d[1]<=d[2]): continue
        for z12 in range(0,R+1):
          for z13 in range(0,R+1):
            for z23 in range(-R,R+1):
              Z=[[d[0],z12,z13],[z12,d[1],z23],[z13,z23,d[2]]]
              if det3([[ (1 if i==j else 0)+a*Z[i][j] for j in range(3)] for i in range(3)])!=1: continue
              if det3([[ ((1+b*ap) if i==j else 0)-ap*Z[i][j] for j in range(3)] for i in range(3)])!=1: continue
              ev=np.linalg.eigvalsh(np.array(Z,dtype=float))
              if ev[0]>lo-1e-12 and ev[-1]<hi+1e-12:
                  sols+=1; ex=(Z,ev)
      if sols: print("a",a,"a'",ap,"b",b,"sols",sols,ex,flush=True)
print("done")
