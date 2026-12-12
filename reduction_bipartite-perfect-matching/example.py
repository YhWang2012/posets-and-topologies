"""Enumerate both sides independently for n = 0,...,4. Python 3.10+."""
from itertools import permutations, product
from math import factorial


def count(n):
    points = range(n)
    perms = list(permutations(points))
    preorders = marked = active = 0
    for rows in product(range(1 << n), repeat=n):
        # Row a contains all successors of a.  Test reflexivity and transitivity.
        preorders += all(rows[i] >> i & 1 for i in points) and all(
            rows[i] & ~rows[a] == 0
            for a in points for i in points if rows[a] >> i & 1
        )
        # For edge (i,j), each neighbor a of j must contain row i.
        good = [
            sum(1 << j for j in points if rows[i] >> j & 1 and all(
                rows[i] & ~rows[a] == 0 for a in points if rows[a] >> j & 1
            ))
            for i in points
        ]
        permanent = sum(all(good[i] >> p[i] & 1 for i in points) for p in perms)
        marked += permanent
        active += permanent > 0
    assert marked == factorial(n) * preorders
    return 1 << (n * n), active, marked, preorders


if __name__ == "__main__":
    print("n  candidates  positive  sum_per  T(n)")
    for n in range(5):
        print(n, *count(n), sep="  ")
