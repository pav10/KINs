import sys
from wcount import *
def allw(u1,u2,u3,th):
    out=[]
    hiA=u1+1/float(cfv([u2,u3,u2,u1]))
    for Y in shapes(0,u1,u1+1,-1e-9,hiA):
        p=caseA(u1,u2,u3,Y)
        if len(p)>=th: out.append(('A',Y,sorted(p)))
    e=1/float(cfv([u2,u1]))
    for Y in shapes(0,u3,u3+1,-e,u3+e):
        p=caseB(u1,u2,u3,Y)
        if len(p)>=th: out.append(('B',Y,sorted(p)))
    return out
if __name__=="__main__":
    th=int(sys.argv[1])
    for x in sys.argv[2:]:
        u1,u2,u3=map(int,x.split(','))
        r=allw(u1,u2,u3,th)
        print(u1,u2,u3,len(r),flush=True)
        for t in r: print("   ",t,flush=True)
