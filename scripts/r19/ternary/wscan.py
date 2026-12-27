import sys
from wcount import mW
L=[tuple(map(int,x.split(','))) for x in sys.argv[1:]]
for (u1,u2,u3) in L:
    print(u1,u2,u3,mW(u1,u2,u3),flush=True)
