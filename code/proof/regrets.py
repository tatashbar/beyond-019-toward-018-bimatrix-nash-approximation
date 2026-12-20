"""Exact regret check. Use python3 regrets.py profile.json or omit the file for tests."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

BOUND = F(18630, 100000)

def rational(t):
    if type(t) not in (str, int, F):
        raise ValueError("Use integers or rational strings.")
    return F(t)

def regrets(A, B, x, y):
    x, y = tuple(map(rational, x)), tuple(map(rational, y))
    for v in (x,y):
        if not v or min(v)<0 or sum(v)!=1:
            raise ValueError("Invalid probability vector.")
    m,n = len(x),len(y)
    for M in (A,B):
        if len(M)!=m or any(len(row)!=n for row in M):
            raise ValueError("Incompatible dimensions.")
    row = [sum(rational(t)*p for t,p in zip(a,y)) for a in A]
    col = [sum(p*rational(b[j]) for p,b in zip(x,B)) for j in range(n)]
    return max(row)-sum(p*t for p,t in zip(x,row)), max(col)-sum(p*t for p,t in zip(y,col))

def tests():
    z = [[0]*3 for _ in range(2)]
    if regrets(z,z,[1,0],['1/3']*3)!=(0,0):
        raise ArithmeticError('continuum')
    A,B=[[1,0],[0,1]],[[0,1],[1,0]]
    u=[F(1,2)]*2
    if regrets(A,B,u,u)!=(0,0):
        raise ArithmeticError('binary game')
    for d in (BOUND,BOUND+F(1,10**60)):
        if regrets([[1],[0]],[[0],[0]],[1-d,d],[1])!=(d,0):
            raise ArithmeticError('threshold')
    for x in ([-1,2],[0,0],[1,1],[1]):
        try:
            regrets(A,B,x,u)
        except ValueError:
            continue
        raise ArithmeticError('invalid profile accepted')
    print('PASS. Exact regret tests, including ties, invalid profiles and threshold.')

if __name__=='__main__':
    if len(sys.argv)==1:
        tests()
    else:
        data=json.loads(Path(sys.argv[1]).read_text(),parse_float=F)
        a,b=regrets(**data)
        print('row regret',a,'column regret',b,'exact equilibrium',max(a,b)==0,
              'meets 18630/100000',max(a,b)<=BOUND)
