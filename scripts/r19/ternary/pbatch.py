import sys
from pencil import run
from pe import pvecs
for line in open(sys.argv[1]):
    D=int(line.split()[0]); C=eval(line[line.index('['):line.index(']')+1])
    if C[1]<2 or C[3]<2: continue
    if max(C[1],C[3])>int(sys.argv[2]): continue
    B=max(C[1],C[3])+1
    r=run(D,B,3,show=False)
    tri=[x for x in r if all(k in x[0] for k in (0,1,2))]
    print(D,C,"n3",len(r),"triples",len(tri),tri[:3],flush=True)
