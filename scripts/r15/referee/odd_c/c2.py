import sys; sys.path.insert(0,'.')
from cert import run, continuants
def uni(b,c,U,r,S,label,shift=0):
    a=b*c*c; P=[U,b]+[a,b]*r+[U]
    h,g,_,h2=continuants(P); dU=U*U-a*U-c*c
    assert (h-2*U+a)%dU==0
    t=(h-2*U+a)//dU + shift*h
    return run(P,t,1,c,S,label)
if __name__=="__main__": print(uni(2,2,11,6,[[1,2],[2,3]],"s16 D=23098987642383235"))
if __name__=="__main__": print(uni(3,2,13,2,[[1,2],[2,5]] if False else [[2,3],[3,4]],"s8 D=7292673245 (claimed 14)"))
