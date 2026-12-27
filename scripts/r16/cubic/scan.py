import sys; sys.path.insert(0,'.')
from chains import *
import time
lo,hi=int(sys.argv[1]),int(sys.argv[2])
L=list(pari(f"nflist(\"C3\",[{lo},{hi}])"))+list(pari(f"nflist(\"S3\",[{lo},{hi}],0)"))
out=[]
for f in L:
    if int(pari.nfdisc(f))<0: continue
    pr=pari.polredabs(f)
    coeffs=[int(c) for c in pari.Vecrev(pr)]
    t=time.time()
    try:
        best,rec=search(coeffs,Tmax=10,W=5)
    except Exception as e:
        print('ERR',coeffs,e); continue
    print(int(pari.nfdisc(pr)),coeffs,best,len(rec['orthants'][0]['indecomposables']),round(time.time()-t,1),flush=True)
