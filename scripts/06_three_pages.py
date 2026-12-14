"""Check 6. A label shared across three pages: the correction at the binding.

Setting (the "book model"): three Euclidean half-planes glued along a common line, any two
of which form a flat plane. Three sites, one per page, at distances a_1, a_2, a_3 from the
same point of the binding. Write par(a) = 1 / (1/a_1 + 1/a_2 + 1/a_3).

Lower bound (stated in OpenAI's manuscript "The matrix multiplication exponent is nine
fourths", tripod principle, for any three sites at pairwise distances a_i + a_j):

        price >= sum(a) - par(a)

Upper bound (derived here from three rules the manuscripts state for widths: monotone,
submodular on intersecting sets, half-perimeter on flat convex regions), adding two auxiliary
points on the binding at distance delta from the foot:

        price <= min_delta  sum_i sqrt(a_i^2 + delta^2) - delta   <=  sum(a) - par(a) / 2

Also checked:
  * closed form  sum(a) - par(a) = (a1+a2)(a1+a3)(a2+a3) / (a1 a2 + a1 a3 + a2 a3);
  * the denominator counts the spanning trees of the graph made of three paths of lengths
    a_1, a_2, a_3 joined at both ends (Kirchhoff), i.e. the order of its critical group;
  * the mirror example of the ERH manuscript: W({O, V, V'}) - W({O, V}) = 1.
"""
import math
import random
from fractions import Fraction

from common import det_int, half_perimeter

random.seed(3)


def par(a):
    return 1 / sum(1 / x for x in a)


# closed form, exact rational arithmetic
for _ in range(2000):
    a = [Fraction(random.randint(1, 50), random.randint(1, 9)) for _ in range(3)]
    psi = a[0] * a[1] + a[0] * a[2] + a[1] * a[2]
    assert sum(a) - par(a) == (a[0] + a[1]) * (a[0] + a[2]) * (a[1] + a[2]) / psi
print("closed form  sum - par = product of the three pairwise distances / (a1a2 + a1a3 + a2a3): PASS on 2000 rational triples")


def theta_spanning_trees(a):
    """Number of spanning trees of the graph with two hubs joined by three paths of a_i unit edges."""
    nodes = ["O", "X"]
    edges = []
    for i, length in enumerate(a):
        prev = "O"
        for k in range(1, length):
            v = ("p", i, k)
            nodes.append(v)
            edges.append((prev, v))
            prev = v
        edges.append((prev, "X"))
    idx = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    lap = [[0] * n for _ in range(n)]
    for u, v in edges:
        i, j = idx[u], idx[v]
        lap[i][i] += 1
        lap[j][j] += 1
        lap[i][j] -= 1
        lap[j][i] -= 1
    return det_int([row[1:] for row in lap[1:]])


for a in [(1, 1, 1), (1, 1, 2), (1, 2, 3), (2, 3, 5), (4, 4, 7)]:
    trees = theta_spanning_trees(a)
    psi = a[0] * a[1] + a[0] * a[2] + a[1] * a[2]
    assert trees == psi
    print(f"   arms {a}: spanning trees = {trees} = a1a2 + a1a3 + a2a3")
print("the denominator is a spanning-tree count (Kirchhoff): PASS")


def upper(a, d_minus, d_plus):
    """sum of the three triangle widths minus twice the width of the auxiliary segment."""
    beta = d_minus + d_plus
    return sum((beta + math.hypot(x, d_minus) + math.hypot(x, d_plus)) / 2 for x in a) - 2 * beta


def best_upper(a):
    lo, hi = 0.0, 10.0 * max(a)
    f = lambda d: upper(a, d, d)
    for _ in range(200):  # ternary search, the symmetric function is convex in delta
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if f(m1) < f(m2):
            hi = m2
        else:
            lo = m1
    delta = (lo + hi) / 2
    val = f(delta)
    # the asymmetric choice does not do better (coarse grid around the optimum)
    for i in range(-20, 21):
        for j in range(-20, 21):
            dm, dp = max(0.0, delta * (1 + i / 40)), max(0.0, delta * (1 + j / 40))
            assert upper(a, dm, dp) >= val - 1e-9
    return val, delta


print()
print(f"{'arms':>12} {'lower':>9} {'upper':>9} {'sum-par/2':>10} {'sum':>7} {'par':>7}")
for a in [(1, 1, 1), (1, 1, 2), (1, 2, 3), (1, 1, 10), (0.2, 1, 1), (3, 3, 3)]:
    s, p = sum(a), par(a)
    val, delta = best_upper(a)
    assert s - p <= val + 1e-9 <= s - p / 2 + 1e-9 < s
    print(f"{str(a):>12} {s - p:>9.4f} {val:>9.4f} {s - p / 2:>10.4f} {s:>7.3f} {p:>7.4f}")
assert abs(best_upper((1, 1, 1))[0] - 2 * math.sqrt(2)) < 1e-9
print("sum - par <= upper <= sum - par/2 < sum (cut count); unit arms give exactly 2*sqrt(2): PASS")

# the mirror example of the ERH manuscript: a label at V on page one and its permuted copy at V on page two
O, V, V_reflected = (0.0, 0.0), (-1.0, 1.0), (-1.0, -1.0)
gain = half_perimeter([O, V, V_reflected]) - half_perimeter([O, V])
assert abs(gain - 1.0) < 1e-12
print(f"mirror example: W(O, V, V') - W(O, V) = {gain:.6f}: PASS")
