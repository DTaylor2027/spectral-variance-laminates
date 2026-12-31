"""Bound the selected mass of a specific oriented target in a normalized tree."""
from fractions import Fraction as F
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

C=F("1.2531357075")
with open("paths.json") as file:
    records=json.load(file)["paths"]
for row in records:
    h=list(map(F,row["H"]))
    m=F(row["selected_probability"])
    assert sum(h)==0 and 0<m<1
    normsq=sum(x*x for x in h)
    a_cap=3*C/(3*C+normsq)
    def cost(t):
        return F(3,4)*(t*sum(max(x,0)**3 for x in h)
                       +t**3/(1-t)**2*sum(max(-x,0)**3 for x in h))
    left=F(0)
    right=F(1)
    for j in range(75):
        mid=(left+right)/2
        if cost(mid)>2*C:right=mid
        else:left=mid
    assert cost(left)<=2*C<cost(right)
    cap=min(a_cap,right)
    print(row['id'], "A cap %.9f  B cap %.9f  upper %.9f  B needed %.9f" %
           tuple(map(float,[a_cap,right,cap,cost(m)])))
    if row["id"]=="S1":
        assert cap<F(".3613") and cost(m)>F("23.44")
    if row["id"]=="S2":
        assert cap<F(".892") and cost(m)>F("6.17")
