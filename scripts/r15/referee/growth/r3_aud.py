from math import isqrt
def cf_sqrt(N):
    a0=isqrt(N); m,d,a=0,1,a0; out=[]
    while True:
        m=d*a-m; d=(N-m*m)//d; a=(a0+m)//d; out.append(a)
        if a==2*a0: return out
for p in (814531, 7956859):
    per=cf_sqrt(p); L=len(per); c=per*3
    best=0
    for i in range(L):
        # length of stretch with period 2 starting at i
        j=i
        while j+2<len(c) and c[j+2]==c[j] and j-i<L: j+=1
        best=max(best,(j-i+2)//2)
    print(p,"period",L,"max repetitions of a 2-periodic pattern",best)
