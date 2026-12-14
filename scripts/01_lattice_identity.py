"""Check 1. For an injective integer matrix phi : Z^r -> Z^n,

        volume(phi) = torsion(phi) * height(phi)

where volume^2 = det(phi^T phi), torsion = order of the torsion of coker(phi)
(= product of the invariant factors = gcd of the maximal minors), and
height = covolume of the saturation of the image (so height^2 is an integer >= 1).
"""
import itertools
import math
import random

from common import det_int, smith

random.seed(5)
checked = 0
examples = []
for _ in range(400):
    n = random.randint(3, 5)
    r = random.randint(2, n - 1)
    A = [[random.randint(-4, 4) * random.choice([1, 1, 2, 3]) for _ in range(r)] for _ in range(n)]
    minors = [det_int([A[i] for i in rows]) for rows in itertools.combinations(range(n), r)]
    sum_sq = sum(m * m for m in minors)
    if sum_sq == 0:
        continue  # not injective
    gram = [[sum(A[k][i] * A[k][j] for k in range(n)) for j in range(r)] for i in range(r)]
    vol2 = det_int(gram)
    torsion = math.prod(smith(A))
    gcd_minors = 0
    for m in minors:
        gcd_minors = math.gcd(gcd_minors, abs(m))
    assert vol2 == sum_sq, "Cauchy-Binet failed"
    assert torsion == gcd_minors, "torsion != gcd of maximal minors"
    assert vol2 % (torsion * torsion) == 0 and vol2 // (torsion * torsion) >= 1, "height^2 is not an integer >= 1"
    checked += 1
    if len(examples) < 4:
        examples.append((r, n, vol2, torsion, vol2 // (torsion * torsion)))

print(f"volume^2 = torsion^2 * height^2 with height^2 an integer >= 1: PASS on {checked} random integer matrices")
for r, n, v, t, h in examples:
    print(f"  Z^{r} -> Z^{n}: volume^2 = {v}, torsion = {t}, height^2 = {h}")
