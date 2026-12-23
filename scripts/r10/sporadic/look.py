import sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from complete import FieldData
from indec import indecomposables
from rqf import QF
from fractions import Fraction as F
D=int(sys.argv[1])
fd=FieldData(D)
print('eps',fd.eps,fd.Neps)
I=indecomposables(D)
for a in I: print(a, a.norm(), [fd.class_of[i] for i in range(len(fd.reps)) if fd.reps[i]==a])
for i,r in enumerate(fd.reps): print(i, r, r.norm(), 'class', fd.class_of[i])
