#!/usr/bin/env python3
"""Rebuild W22 and the 21 direct tables from earlier counts, aggregates and residues.

Usage (Python 3.8+, standard library):
    python3 generator/generate_w22.py
    python3 generator/generate_w22.py --out another-directory
    python3 generator/generate_w22.py --keys > shapes.in

The input paths are explicit. This recovery step uses the earlier 19-point
checkpoint known.tsv. It never reads W22.tsv, direct/*.tsv, solution.in, the
target plan, T(22) or P(22). For a separate recursive enumerator see count_wheel.cpp.
"""
import argparse
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, groupby
from math import comb, gcd, prod
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"
PRIMES = (1000000007, 1000000009, 998244353, 1004535809, 469762049)
MOD = prod(PRIMES)
CRT = tuple(MOD // p * pow(MOD // p, -1, p) for p in PRIMES)


def check(test, message):
    if not test:
        raise ValueError(message)


def exact(x, y):
    q, r = divmod(x, y)
    check(not r, f"non-exact division: {x}/{y}")
    return q


def lines(path):
    return (DATA / path).read_text(encoding="ascii").splitlines()


def numbers(line):
    return tuple(map(int, line.split()))


def orbit(k):
    z = k[1:]
    return {(k[0],) + t[i:] + t[:i] for t in (z, z[::-1]) for i in range(6)}


def shape(*k):
    check(len(k) == 7 and min(k) >= 0 and sum(k) <= 19, f"invalid shape {k}")
    return min(orbit(k))


def keys():
    """Choose six separators among 25 positions, then take one key per D6 orbit."""
    ordered = []
    covered = 0
    for bars in combinations(range(25), 6):
        cuts = (-1,) + bars + (25,)
        k = tuple(cuts[i+1]-cuts[i]-1 for i in range(7))
        images = orbit(k)
        if k == min(images):
            ordered.append(k)
            covered += len(images)
    check(len(ordered) == 15497 and covered == comb(25, 6), "incomplete key space")
    return ordered


def put(table, k, value):
    check(value > 0 and table.setdefault(k, value) == value, f"conflict at {k}")


def input_table(path, count, upper):
    out = {}
    for line in lines(path):
        r = numbers(line)
        k = r[:-1]
        check(k == shape(*k) and sum(k) <= upper and k not in out, f"bad key in {path}: {k}")
        put(out, k, r[-1])
    check(len(out) == count, f"wrong number of rows in {path}")
    return out


@lru_cache(None)
def coordinate(k):
    """Use the same additional identifications as the 773-column system.

    Empty rim groups split the ring into paths. These reductions only identify
    variables of the linear system; every D6 representative is output separately.
    """
    c, *z = k
    if 0 not in z:
        return k
    cut = z.index(0)
    parts = [tuple(run) for filled, run in groupby(z[cut:]+z[:cut], bool) if filled]

    def pack(center, *words):
        tail = tuple(x for word in words for x in word+(0,))
        return shape(center, *tail, *([0]*(6-len(tail))))

    if not parts:
        return pack(0, (c,))
    if len(parts) == 1:
        w = parts[0]
        if len(w) <= 2:
            a, b, d = sorted((c,) + w + (0,)*(2-len(w)))
            return pack(a, (b,d))
        if len(w) == 3:
            a, b, d = w
            if b < c:
                return pack(b, (a,c,d))
            if c == 0:
                return pack(b, (a,), (d,))
    if len(parts) == 2:
        a, b = parts
        if len(a) == len(b) == 1:
            return pack(c, *sorted(parts))
        if c <= 2:
            return min(pack(c, x, y) for x in (a,a[::-1]) for y in (b,b[::-1]))
    return k


def solve(n, equations):
    """Sparse fraction-free elimination. Column n is the constant term."""
    basis = {}
    for raw in sorted(equations, key=len):
        row = {j:x for j,x in raw.items() if x}
        while row:
            i = min(row)
            check(i < n, "inconsistent affine equations")
            if i not in basis:
                basis[i] = row
                break
            pivot = basis[i]
            g = gcd(row[i], pivot[i])
            a, b = pivot[i]//g, row[i]//g
            row = {j:a*row.get(j,0)-b*pivot.get(j,0) for j in row.keys() | pivot.keys()}
            row = {j:x for j,x in row.items() if x}
            g = reduce(gcd, row.values(), 0)
            if g > 1:
                row = {j:x//g for j,x in row.items()}
    check(len(basis) == n, f"underdetermined: rank {len(basis)} of {n}")
    vector = [0]*n + [1]
    for i in reversed(range(n)):
        row = basis[i]
        vector[i] = exact(-sum(x*vector[j] for j,x in row.items() if j != i), row[i])
        check(vector[i] > 0, f"nonpositive count in column {i}")
    for i, row in enumerate(equations):
        check(sum(x*vector[j] for j,x in row.items()) == 0, f"residual at equation {i}")
    return vector[:-1]


def batch(name, m, length):
    """Read the final order of one aggregate, removing the common scale."""
    sections = "\n".join(lines(f"aggregate/{name}.txt")).strip().split("\n\n")
    selected = [b.splitlines()[1:] for b in sections if b.startswith(f"@{m}\n")]
    check(len(selected) == 1 and len(selected[0]) == length+1, f"bad batch {name}")
    header, *rows = selected[0]
    order, scale, *_ = numbers(header)
    # The seven-label batch already uses unscaled integer weights.
    expected_scale = 1 if name == "core7" else 27720**max(m-10, 0)
    check(order == m and scale == expected_scale, f"scale in {name}")
    values = []
    for i, row in enumerate(rows):
        j, x = numbers(row)
        check(i == j and x >= 0, f"row order in {name}")
        values.append(exact(x, scale))
    return values


def fixed_arms():
    """Undo the label multiplicities in the arm, corner and four-neighbour sums."""
    out = {"arm13":{}, "corner13":{}, "fourcap":{}}
    rows = batch("arm13", 12, 9)
    patterns = [(0,3,2,3,2,0),(0,3,3,3,2,0),(0,3,2,2,2,1),
                (2,3,2,2,0,1),(2,3,3,2,0,1),(3,3,1,2,0,1),
                (4,3,0,2,0,1),(0,2,0,2,4,2),(0,2,1,2,3,2)]
    for z, x in zip(patterns, rows):
        p, b = z[0]+z[4], z[2]
        mult = (1 if p == 2 else 12)*comb(12,p-1)*comb(13-p,b)
        put(out["arm13"], shape(13-p-b,*z), exact(x,mult))

    rows = batch("corner13", 12, 34)
    unit = exact(360360, 13)
    # The release keeps this 16-vertex control in the same file.
    put(out["corner13"], shape(13,3,0,0,0,0,0), exact(rows[2],unit))
    put(out["corner13"], shape(13,0,3,0,0,0,3), exact(rows[3],unit))
    for j in range(4,34):
        a, offset = divmod(j-4,6)
        b = offset+2
        x,y = (2 if a == 4 else 3), (2 if a in (1,3) else 3)
        d,h = int(a >= 2), int(a in (1,3,4))
        k = shape(13-b-d,0,x,b,y,d,h)
        put(out["corner13"], k, exact(rows[j],(unit if a<2 else 1)*comb(13-d,b)))

    rows = batch("fourcap", 12, 22)
    patterns = [(0,4,2,0),(0,5,2,0),(0,6,2,0),(1,3,2,0),(1,4,2,0),
                (1,5,2,0),(1,6,2,0),(1,7,2,0),(2,2,2,0),(2,3,2,0),
                (2,4,2,0),(3,1,2,0),(3,2,2,0),(4,0,1,1),(5,0,1,1),
                (6,0,1,1),(1,3,1,1),(1,4,1,1),(2,2,1,1),(2,3,1,1)]
    for (a,b,j,k), x in zip(patterns,rows):
        p,r = (a,b) if a else (b,0)
        unit = 1 if p<=2 else 2 if p==3 else 420
        mult = unit*comb(12,p-1)*comb(13-p,r)
        put(out["fourcap"],shape(13-a-b,a,4,b,j,0,k),exact(x,mult))
    return out


def core(t):
    """Direct terms and linear forms from one marked label in each core."""
    m = 18-t
    width = m+1
    q = batch(f"core{t}", m, 281 if t==6 else 439)
    direct, forms = {}, []
    for l in range(m):
        for r in range(l,m-l):
            check(q[7+12*l+r] == q[7+12*r+l], "asymmetric marked counts")
            value = exact(q[7+12*l+r], m*comb(m-1,l)*comb(m-1-l,r))
            form = Counter()
            for i in range(3):
                for j in range(t+1):
                    k = shape(m-1-l-r,i,2-i,l,j,t-j,r)
                    form[k] += comb(2,i)*comb(t,j)
            forms.append((form, value))
    for b in range(5 if t==6 else 12):
        for d in range(m-b+1):
            for x in range(2):
                k = shape(m-b-d,b,t,d,1-x,x,0)
                value = exact(q[151+2*(width*b+d)+x], comb(m,b)*comb(m-b,d))
                put(direct,k,value)
    return direct, forms

def ten(low, known):
    """Solve for the five omitted ten-point classes using four marks and one disjoint pair."""
    rows = {}
    for line in lines("aggregate/tensum9.txt"):
        block, tag, b, d, x = line.split()
        if tag == "S":
            continue
        k = tag, int(b), int(d)
        check(int(block) == len(rows.setdefault(k,[])), "invalid ten-point block")
        rows[k].append(int(x))
    check(len(rows)==121 and all(len(row)==6 for row in rows.values()), "ten-point inputs")

    def marked(b,d):
        return 10*comb(9,b)*comb(9-b,d)*sum(
            comb(9,i)*low[shape(9-b-d,d,9-i,i,b,0,0)] for i in range(10))

    targets = {("M",0,d):marked(0,d) for d in range(4)}
    targets["D",3,4] = comb(10,3)*comb(7,4)*known[shape(3,3,9,4,0,0,0)]
    equations = []
    for key, y in targets.items():
        c, *coeff = rows[key]
        equations.append(dict(enumerate(coeff+[c-y])))
    weights = [1]+solve(5,equations)
    direct = {}
    for (kind,b,d), r in rows.items():
        x = sum(a*y for a,y in zip(r,weights))
        if kind == "D":
            put(direct,shape(10-b-d,b,9,d,0,0,0),exact(x,comb(10,b)*comb(10-b,d)))
        else:
            check(kind=="M" and x==marked(b,d), "ten-point moment mismatch")
    return direct


# Each tuple gives the core size, the opposite group, the storage order and
# the last three group sizes in each labelled summation.
TWO = [(2,0,0),(0,2,0),(1,0,1),(1,1,0),(1,0,0),(0,1,0),(0,0,0)]
ONE = TWO[-3:]
THREE = [(2,1,0),(1,1,1),(1,2,0),(0,3,0),(1,1,0),(2,0,1),(1,0,1),(3,0,0)]
BATCHES = {
    "four": (10,5,False,[(2,2,0),(1,2,1)]), "eleven3": (11,5,True,THREE),
    "ten7": (10,7,True,TWO), "reuse710": (7,10,True,TWO),
    "eleven4": (11,4,False,[(2,2,0),(1,2,1),(3,1,0),(2,1,1),(1,3,0)]),
    "fiveextra": (10,4,False,[(3,2,0),(2,3,0),(2,2,1),(1,3,1)]),
    "twelve4": (12,4,True,THREE), "nine8": (9,8,True,TWO),
    "eight9": (8,9,True,TWO), "twelve5": (12,5,True,TWO),
    "eight10": (8,10,True,ONE), "ten8": (10,8,True,ONE), "eleven6": (11,6,True,TWO)
}


def reconstruct(residues, scale=1):
    check(len(residues)==5 and all(0<=x<p for x,p in zip(residues,PRIMES)), "bad residues")
    # Remove the invertible scale before applying the uniqueness bound.
    return sum(a*x*pow(scale,-1,p) for a,x,p in zip(CRT,residues,PRIMES)) % MOD


def residue_tables(limit):
    check(MOD > 3**12*limit, "insufficient CRT modulus")
    tables = {}
    for name,(m,t,seq,labels) in BATCHES.items():
        z = numbers(" ".join(lines(f"residues/{name}-mods.in")))
        area = (m+1)**2
        stride = area*len(labels)
        check(len(z)==5*stride, name)
        tab = {}
        for i,tail in enumerate(labels):
            for cell in range(area):
                b,d = divmod(cell,m+1)
                index = cell*len(labels)+i if seq else i*area+cell
                x = reconstruct(z[index::stride], 27720**max(m-10,0))
                if b+d > m:
                    check(x == 0, "nonempty padded cell")
                    continue
                v = exact(x,comb(m,b)*comb(m-b,d))
                check(v<=limit, "bad CRT value")
                put(tab,shape(m-b-d,b,t,d,*tail),v)
        tables[name] = tab
    for name,sd,su,expected in [("prof1244",4,4,175),("prof1235",3,5,144)]:
        tab, seen = {}, set()
        for line in lines(f"residues/{name}-cells.in"):
            m,d,u,flag,cap,l,r,i,j,mult,recorded,*z = numbers(line)
            check((m,d,u,flag)==(12,sd,su,1) and l+r<=cap and 0<=i<=d and 0<=j<=u, name)
            check((l,r,i,j) not in seen, name)
            seen.add((l,r,i,j))
            den = m*comb(m-1,l)*comb(m-1-l,r)*comb(d,i)*comb(u,j)
            # The labelled sum may exceed den-independent CRT bounds. Divide
            # by the unit den in each residue field before reconstructing W.
            check(den==mult and gcd(den,MOD)==1, "invalid multiplicity")
            value = reconstruct(z,den)
            check(value<=limit and value==recorded, "profile cross-check")
            put(tab,shape(m-1-l-r,i,d-i,r,j,u-j,l),value)
        check(len(seen)==expected, name)
        tables[name] = tab
    return tables


def recover(ordered, known, tables, forms):
    columns = [numbers(line) for line in lines("certificates/columns.tsv")]
    pos = {k:i for i,k in enumerate(columns)}
    check(len(pos)==len(columns)==773 and all(coordinate(k)==k for k in columns), "bad columns")
    fixed = {}
    for k,v in known.items():
        check(sum(k)==19, "wrong checkpoint order")
        put(fixed,coordinate(k),v)
    n = len(columns)
    equations = []
    # Only the original 1,546 affine rows. Do not read the objective or the
    # archived row-reduction data that follow them.
    with (DATA/"certificates/matrix.in").open(encoding="ascii") as f:
        check(numbers(next(f))==(n,1546,687), "wrong system")
        for _ in range(1546):
            r = numbers(next(f))
            row = dict(zip(r[1::2],r[2::2]))
            check(len(r)==2*r[0]+1 and len(row)==r[0] and min(row)>=0 and max(row)<=n, "bad row")
            equations.append(row)

    # Treat all 773 columns as unknowns, including the ones with earlier values.
    for name in ("corner13","arm13","fourcap","core7","core6","ten19"):
        for k,v in tables[name].items():
            if sum(k) != 19:
                continue
            key = coordinate(k)
            if key in pos:
                equations.append({pos[key]:1,n:-v})
            else:
                check(fixed[key]==v, f"{name} contradicts the checkpoint at {k}")
    for terms, y in forms:
        eq = Counter({n:-y})
        for k,a in terms.items():
            key = coordinate(k)
            if key in pos:
                eq[pos[key]] += a
            else:
                eq[n] += a*fixed[key]
        equations.append(dict(eq))
    values = solve(n,equations)
    print(f"PASS rank {n}, {len(equations)} affine equations checked")
    for k,v in zip(columns,values):
        put(fixed,k,v)
    result = {k:fixed[coordinate(k)] for k in ordered}
    check(all(result[k]==v for k,v in known.items()), "earlier values disagree")
    print(f"PASS {len(known)} checkpoint keys, {len(result)-len(known)} additional W22 keys")
    return result


def write_table(path, table):
    with path.open("xb") as f:
        for k,x in sorted(table.items()):
            f.write((" ".join(map(str, (*k,x)))+"\n").encode("ascii"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keys", action="store_true", help="print only the 15,497 seven-column inputs")
    parser.add_argument("--out", type=Path, default=Path("rebuilt"), help="new output directory")
    args = parser.parse_args()
    if not args.keys and args.out.exists():
        parser.error(f"{args.out} already exists. Specify a new path with --out.")
    ordered = keys()
    if args.keys:
        for k in ordered:
            print(*k)
        return
    known = input_table("wheels/known.tsv",15307,19)
    low = input_table("wheels/low.tsv",43130,18)
    limit = known[shape(19,0,0,0,0,0,0)]
    tables = fixed_arms()
    forms = []
    for t in (7,6):
        tables[f"core{t}"], extra = core(t)
        forms.extend(extra)
    tables["ten19"] = ten(low,known)
    result = recover(ordered,known,tables,forms)
    tables.update(residue_tables(limit))
    check(len(tables)==21 and sum(map(len,tables.values()))==4458, "direct table counts")
    for name, table in tables.items():
        for k,x in table.items():
            check(x==(result if sum(k)==19 else low)[k], f"{name}: wrong count for {k}")
    check(max(result.values())<=limit, "W22 range")
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"direct").mkdir()
    write_table(args.out/"W22.tsv",result)
    for name,table in tables.items():
        write_table(args.out/"direct"/(name+".tsv"),table)
    print(f"PASS {len(result)} W22 rows and 4458 rows in 21 direct tables written to {args.out}")


if __name__ == "__main__":
    main()
