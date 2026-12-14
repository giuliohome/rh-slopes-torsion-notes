"""Check 5. A cut-by-cut identity of Riemann-Roch shape for abelian codes.

For a subgroup (code) C of A = prod_j A_j and a set S of coordinates (one side of a cut),
the state space at the cut has size

    r_C(S) = |pi_S C| |pi_{S^c} C| / |C|          (Forney-Trott)

and satisfies

    r_C(S) = |A_S| / ( |C_S| * |(C^perp)_S| )

where C_S are the codewords supported in S and (C^perp)_S the dual codewords supported in S.
In logarithms: states = alphabet - codewords on that side - dual codewords on that side.

The companion manuscript "Arithmetic tensor geometry" states that the price of the code tensor
is the average over hyperplane cuts of log r_C ("Gaussian cut formula for abelian codes").
The last check is the simplest case: a label shared by the vertices of a unit equilateral
triangle has price 3/2, half the perimeter.
"""
import itertools
import math
import random

random.seed(7)


def span(gens, mod, n):
    C = {tuple([0] * n)}
    frontier = [tuple([0] * n)]
    while frontier:
        new = []
        for c in frontier:
            for g in gens:
                d = tuple((a + b) % mod for a, b in zip(c, g))
                if d not in C:
                    C.add(d)
                    new.append(d)
        frontier = new
    return C


def dual(C, mod, n):
    return {d for d in itertools.product(range(mod), repeat=n)
            if all(sum(a * b for a, b in zip(d, c)) % mod == 0 for c in C)}


def check(mod, n, trials):
    count = 0
    for _ in range(trials):
        k = random.randint(1, n - 1)
        gens = [tuple(random.randrange(mod) for _ in range(n)) for _ in range(k)]
        C = span(gens, mod, n)
        D = dual(C, mod, n)
        assert len(C) * len(D) == mod ** n
        for r in range(n + 1):
            for S in itertools.combinations(range(n), r):
                Sc = [j for j in range(n) if j not in S]
                pi_S = len({tuple(c[j] for j in S) for c in C})
                pi_Sc = len({tuple(c[j] for j in Sc) for c in C})
                C_S = sum(1 for c in C if all(c[j] == 0 for j in Sc))
                D_S = sum(1 for d in D if all(d[j] == 0 for j in Sc))
                # r_C(S) = pi_S * pi_Sc / |C|  must equal  mod^|S| / (C_S * D_S)
                assert pi_S * pi_Sc * C_S * D_S == len(C) * mod ** len(S)
                count += 1
    return count


total = check(2, 6, 40) + check(4, 4, 40) + check(3, 5, 30)
print(f"states = alphabet / (codewords on the side * dual codewords on the side): PASS on {total} (code, cut) pairs")

# cut formula in the simplest case: shared label on a unit equilateral triangle
pts = [(0.0, 0.0), (1.0, 0.0), (0.5, math.sqrt(3) / 2)]
N = 200000
acc = 0.0
for i in range(N):
    th = 2 * math.pi * (i + 0.5) / N
    proj = [x * math.cos(th) + y * math.sin(th) for x, y in pts]
    acc += max(proj) - min(proj)  # length of the thresholds that separate the three points
price = acc * (2 * math.pi / N) / 4
assert abs(price - 1.5) < 1e-6
print(f"shared label on a unit equilateral triangle: cut average = {price:.6f} = half perimeter: PASS")
