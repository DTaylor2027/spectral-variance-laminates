"""Compare both §20 proofs before rounding, by exact full tensor conversion.

Run using Python 3.9 or later with assertions enabled.
    python3 -B compare.py /path/to/research
Without an argument use the working copy of the manuscript's research folder.
Each chart-edge table has three entries per grid index. The expected count is
3*[11*22*10*10 + 3*31*22*10 + 3*19*31*10] = 186990.
The 11 tables in the first group comprise eight S tables and three G0 tables.
The latter two groups cover all three G1 and all three G2 edges respectively.

This check compares two implementations. Their common mathematical assumptions
and the validity of the positivity argument require separate examination.
"""
import sys
from pathlib import Path
if not __debug__:
    raise RuntimeError('Enable assertions')
sys.dont_write_bytecode = True
root = (Path(sys.argv[1]) if len(sys.argv)>1 else
        Path(__file__).resolve().parents[1]/'research').resolve()
for name in ['audit.py','verify.py']:
    if not (root/name).is_file():
        raise FileNotFoundError(root/name)
sys.path.insert(0,str(root))
import audit as a, verify as v
from math import comb, gcd, prod
from itertools import product
assert Path(a.__file__).resolve()==root/'audit.py'
assert Path(v.__file__).resolve()==root/'verify.py'
count=0
tables=0
for chart in ['T0N','T0F','T1N','T1F','R0N','R0F','R1N','R1F','G0','G1','G2']:
    g=chart.startswith('G')
    poly=v.scores(chart,*v.kernels('G' if g else 'S'))
    for i,j in ([(0,1),(0,2),(1,2)] if g else [(0,1)]):
        shape, arr=a.build(chart,(i,j))
        assert shape=={"G1":(31,22,10),"G2":(19,31,10)}.get(chart,(22,10,10))
        assert len(arr)==3*prod(shape)
        # Tensor Bernstein -> power, classic univariate forward differences along fixed strides
        for axis,d in enumerate(shape):
            stride=3*prod(shape[axis+1:])
            for base in range(0,len(arr),stride*d):
                for off in range(base,base+stride):
                    line=arr[off:off+stride*d:stride]
                    for t in range(d):
                        arr[off+stride*t]=comb(d-1,t)*line[0]
                        line=[y-x for x,y in zip(line,line[1:])]
        p=v.coefficients(poly,i,j)
        for q in p:
            assert all(k < 256**3 and all((k>>(8*h))%256<shape[h] for h in range(3)) for k in q)
        expanded=[q.get(x+256*y+65536*z,0) for x,y,z in product(*map(range,shape)) for q in p]
        g1=gcd(*arr);g2=gcd(*expanded)
        assert g1>0 and g2>0 and [r//g1 for r in arr]==[r//g2 for r in expanded]
        count+=len(arr)
        tables+=1
        print(chart,i,j,len(arr),'identical',flush=True)
assert tables==17 and count==3*(11*22*10*10+3*31*22*10+3*19*31*10)==186990
print('tables',tables,'total',count)

