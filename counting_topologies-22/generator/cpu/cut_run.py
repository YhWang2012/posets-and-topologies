"""Individual extensions K_H by deleting one distinguished point. No floating point operations."""
import os,subprocess,sys
from math import comb
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as Q
from star_rows import atlas,G,P,W
assert __debug__
folder=Path("cut19")
folder.mkdir(exist_ok=True)
def strength(z):
    return Counter((bin(p).count('1'),sum(a>>i&1 for a in z))for i,p in enumerate(z))
