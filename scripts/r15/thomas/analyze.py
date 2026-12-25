import json, glob, re
from collections import Counter
rows=[]
for f in sorted(glob.glob('plx_*.json'), key=lambda s:int(re.findall(r'\d+',s)[0])):
    a=int(re.findall(r'\d+',f)[0]); R=json.load(open(f))
    A=[z for z in R if tuple(z[1][0])==(0,2*a,2)]; B=[z for z in R if tuple(z[1][0])!=(0,2*a,2)]
    mA=max((z[0][0] for z in A),default=0); mB=max((z[0][0] for z in B),default=0)
    selfp=sum(1 for z in R if tuple(z[1][1:4])==tuple(z[1][4:7]))
    famA_ok=all((z[1][3][1]-a*z[1][3][2])**2==1 for z in A)
    dB=Counter((z[1][0][1]-a*z[1][0][2], z[1][0][2]) for z in B)
    rows.append((a,len(R),selfp,len(A),mA,famA_ok,len(B),mB,max(mA,mB)))
    print(a,'pairs',len(R),'self',selfp,'famA',len(A),'maxA',mA,'A:(b1-a b2)^2=1',famA_ok,'other',len(B),'maxOther',mB,'MAX',max(mA,mB),
          ' other deltas (mu-a nu, nu):',sorted(dB.items()))
