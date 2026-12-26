import sys, random, itertools
from math import isqrt
sys.path.insert(0,'.')
from planes_aud import *
def run_full(P,stats,ov=(2,3,4,5)):
    S=sail(P); L=list(S['pts']); h,g=S['h'],S['g']
    for g1,g2 in itertools.combinations(L,2):
        bq=isqrt(g1[1]*g2[1])
        f1=h*g1[0]-g*g1[1]; f2=h*g2[0]-g*g2[1]
        for b1 in range(-bq,bq+1):
            r=isqrt(f1*f2)+1
            for hb in range(g*b1-r, g*b1+r+1):
                if hb%h: continue
                b0=hb//h
                G=((g1[0],b0,g2[0]),(g1[1],b1,g2[1]))
                if not limpos(S,G): continue
                analyse(S,G,stats)
                for m in ov:
                    for G2 in overl(G,m):
                        if limpos(S,G2): analyse(S,G2,stats); stats['ovl']+=1
if __name__=='__main__':
    stats=dict(planes=0,split=0,max=-99,hist={},nsunit=0,ovl=0)
    if sys.argv[1]=='list': Ps=[eval(a) for a in sys.argv[2:]]
    else:
        random.seed(int(sys.argv[2])); Ps=[]
        for _ in range(int(sys.argv[3])):
            half=[random.randint(1,random.choice([2,4,8])) for _ in range(random.randint(1,int(sys.argv[4])))]; Ps.append(half+half[::-1])
    for P in Ps: run_full(P,stats)
    print(len(Ps),'palindromes',stats)
