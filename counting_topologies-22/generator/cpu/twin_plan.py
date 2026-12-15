from twin_compile import *
from pathlib import Path
import sys
def source(cap):
    for d in range(cap+1):
        for s in Path(f'cut19/max{d}.txt').read_text().splitlines():
            j,*z=map(int,s.split())
            if d>=4 and any(x*y>1 for x,y in strength(z)):continue
            yield j,z
if __name__=='__main__':build(10,1,64,source(int(sys.argv[1])))
