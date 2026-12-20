"""Exact LP certificates for the first two fixed-row tests on the startup family.
Regime endpoints suffice for every row interpolated between regimes.
"""
from fractions import Fraction as F
from startup import cols, fixed, stages, P, U, L, check

rows = fixed + sum((stages(i) for i in range(3)), [])
dummies = cols[3:]
def paired(row, mix):
    return tuple(sum(pay[t]*mass for t,mass in mix.items()) for pay in row)
def gains(p,mix):
    row, col = paired(p,mix)
    return max(paired(i,mix)[0] for i in rows)-row, max(p[1].values())-col

eta = F(1,400)
v = F(".40995")
y0 = {t:v/6 for t in dummies}
y0["j"] = 1-v
check(sum(y0.values()) == 1 and gains(P,y0) == (v,v))
gap = min(paired(U,y0)[0]-paired(i,y0)[0] for i in rows if i != U)
check(gap == F(".0514558"))
z = {t:(U[0][t]-P[0][t]+1-P[1][t])/2 for t in cols}
check(min(z.values()) == v and all(z[t] == v for t in y0))
check(v/(1-P[0]['j']) == F(1,2))

d = F(1539,17050)
y1 = {'h':F(76,341), 'l':F(265,341)}
check(sum(y1.values())==1 and gains(U,y1)==(d,d))
check(paired(L,y1)[0]-paired(U,y1)[0]==d)
check(F(".180007") <= F(81,341) < F(260,341) <= 1-F(".180007"))
check(min((81*(L[0][t]-U[0][t])+260*(max(U[1].values())-U[1][t]))/341
          for t in cols) == d)
check(gap>F(".0514") and (v-eta)/(1-P[0]["j"]) > F(".496"))
upper = d+(1-d)*eta/(F(".496")*F(".0514"))
check(upper<F(".18"))
print("PASS. First two LP values", v, d, "gap", gap)
print("PASS. Primary dual deficit", eta, "second regret upper bound",upper, "< 9/50")
