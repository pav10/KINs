import sys, json, itertools, time
from gen import G2
half=int(sys.argv[1]); E=int(sys.argv[2])
t0=time.time(); mx=-99; cnt=0; hist={}
for Lh in itertools.product(range(1,E+1),repeat=half):
    P=list(Lh)+list(Lh)[::-1]
    S,bb,_=G2(P,KU=0)
    ex=bb[0]-S['c']; cnt+=1
    hist[ex]=hist.get(ex,0)+1
    if ex>mx: mx=ex; print('new max',ex,P,bb,flush=True)
print('half',half,'E',E,'count',cnt,'hist',sorted(hist.items()),'sec',round(time.time()-t0))
