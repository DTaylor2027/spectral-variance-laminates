"""Rebuild the CSV files in memory from the recorded raw data. Use --write to save them."""
import argparse
from ast import literal_eval
import csv
from fractions import Fraction as F
import io
import json
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--write', action='store_true')
args = p.parse_args()
if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def data(name):
    return (ROOT / 'v4' / name).read_text(encoding='utf-8')

def table(name, header, rows):
    stream = io.StringIO()
    csv.writer(stream, lineterminator='\n').writerows([header.split(), *rows])
    path = ROOT / (name + '.csv')
    content = stream.getvalue().encode('utf-8')
    if args.write:
        path.write_bytes(content)
    assert path.read_bytes() == content, name
    print('Verified', path.name, len(rows), 'rows')

cases = []
for name in ('research', 'classic'):
    left, right = (data(name+'/'+file+'.log').splitlines() for file in ('verify','audit'))
    for a, b in zip(left, right, strict=True):
        label, i, j, rest = a.split(' ',3)
        shape, (n, depth) = literal_eval(rest.rsplit(' ',1)[0])
        code, pair = b.split(' ',1)
        ij, m = pair.rsplit(' ',1)
        assert label == code and literal_eval(ij) == (int(i),int(j))
        thm = 13 if name=='research' else (3 if label[0]=='G' else 4)
        edge = str(int(i)+1) + str(int(j)+1)
        cases.append([thm,label,edge,1,*shape,3,prod(shape)*3,n,int(m)])

a,b = (data('continuation/'+file+'.log').splitlines() for file in ('verify','audit'))
for i in range(0,10,2):
    chart, rest = a[i].split(' ',1)
    shape = literal_eval(rest.split(' built')[0])
    grid = literal_eval(b[i].split(' shape ')[1].split(' built')[0])
    assert shape[:3] == list(grid[:3]) and prod(grid)==prod(shape)
    boxes, depth = literal_eval(a[i+1].split(' ',1)[1].split(' total')[0])
    cases.append([12,chart,'joint',2 if chart[0]=='T' else 3,*shape,prod(shape),
                  sum(boxes),int(b[i+1].split()[2])])
cases.sort(key=lambda r: [13,12,3,4].index(r[0]))
table('certificate-cases','theorem chart edge edge_count size_a size_v size_c channels entries expansion_boxes interpolation_boxes',cases)

summary=[]
for t in [13,12,3,4]:
    part=[row for row in cases if row[0]==t]
    summary.append([t,len({row[1] for row in part}),*(sum(row[k] for row in part) for k in (3,8,9,10))])
assert summary==[[13,11,17,186990,287,242],[12,5,13,222920,521,553],
                 [3,3,9,186615,312,314],[4,4,4,36300,218,218]]
table('certificate-totals','theorem charts edges entries expansion_boxes interpolation_boxes',summary)

bounds=[]
for line in data('research/transfer.log').splitlines():
    label, text=line.split(' strictly between ')
    lo,hi=text.removesuffix(' in units of 1e-20').split(' and ')
    assert int(hi)-int(lo)==1
    bounds.append([label,'0.'+lo.zfill(20),'0.'+hi.zfill(20)])
assert len(bounds)==4
table('transfer-bounds','quantity lower_exclusive upper_exclusive',bounds)

laws=json.loads(data('classic/joint.json'))['laws']
atoms=[]
rotation=[[-42,19,54],[51,-18,46],[26,66,-3]]
for law in laws:
    masses={}
    for label in law['labels']:
        for branch in label['branches']:
            h=tuple(map(F,branch['H']))
            assert len(h)==3 and sum(h)==0
            weight=F(label['label_probability'])*F(branch['conditioned_on_label'])
            assert weight>0
            masses[h]=masses.get(h,F(0))+weight
    assert len(masses)=={'G':10,'S':8}[law['profile']]
    assert sum(masses.values())==1
    assert all(sum(p*h[i] for h,p in masses.items())==0 for i in range(3))
    assert sum(p*sum(x*x for x in h) for h,p in masses.items())==F(law['A'])
    seen=[set() for _ in rotation]
    for num,(h,p) in enumerate(masses.items(),1):
        y=[sum(F(r,71)**2*x for r,x in zip(row,h)) for row in rotation]
        for col,value in zip(seen,y):
            assert value not in col
            col.add(value)
        atoms.append([law['profile'],num,p,*h,*y])
table('first-hit-atoms','profile atom probability H_1 H_2 H_3 observation_1 observation_2 observation_3',atoms)
