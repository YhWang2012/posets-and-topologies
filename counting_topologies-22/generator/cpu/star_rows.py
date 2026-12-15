from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import comb,gcd
from functools import lru_cache
import json,sys
assert __debug__
def key(c,*z):
    assert len(z)==6
    return min((c,*v[i:],*v[:i]) for v in (z,z[::-1]) for i in range(6))
def readW(name):
    out={}
    for line in Path(name).read_text().splitlines():
        if line.startswith('G '):continue
        *k,v=map(int,line.replace('W ','').split())
        assert v>0 and out.setdefault(tuple(k),v)==v
    return out
def W(c,*z):return data[key(c,*z)]
data=readW('calc/low.tsv')
G=json.loads(Path('calc/moments.json').read_text())
P=json.loads(Path('calc/inputs.json').read_text())[0]
def atlas(m):
    return [list(map(int,l.split()))for l in Path(f'atlas{m}.tsv').read_text().splitlines()]
