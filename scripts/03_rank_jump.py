"""Check 3. The "rank jump" and the "extra digit" as torsion at the auxiliary prime q.

A) Points y = q^m v (v = 0..q-1), polynomials of degree < q: the invariant factors at q
   are exactly 1, q^m, q^(2m), ..., q^((q-1)m); rank mod q is 1, rank over Z is q.
B) Digit power: points z = (q b)^m. When m is a power of q, b^m = b mod q, the digit is
   preserved and the torsion at q does not move.
C) Fixing residues: rows (v, b), c = (v - b) mod q. Knowing c leaves the full rank
   increase from y; knowing c and b leaves none.
"""
import math

from common import rank_mod, smith, vp


def vandermonde(points, size):
    return [[y ** j for j in range(size)] for y in points]


print("A) rank jump: points y = q^m v")
for q, m in ((3, 1), (3, 2), (3, 4), (5, 1), (5, 2), (7, 1)):
    V = vandermonde([q ** m * v for v in range(q)], q)
    inv = smith(V)
    exps = sorted(vp(d, q) for d in inv)
    assert exps == [m * j for j in range(q)]
    assert rank_mod(V, q) == 1 and len(inv) == q
    print(f"   q={q} m={m}: exponents of q in the invariant factors = {exps}; rank mod q = 1; rank over Z = {q}")
print("   invariant factors at q are 1, q^m, ..., q^((q-1)m): PASS")

print("B) digit power: points z = (q b)^m")
for q, m in ((3, 3), (3, 9), (5, 5), (3, 2), (5, 2)):
    pts = [(q * b) ** m for b in range(q)]
    V = vandermonde(pts, q)
    torsion_exp = sum(vp(d, q) for d in smith(V))
    plain = m * q * (q - 1) // 2
    residues = sorted({pow(b, m, q) for b in range(q)})
    is_power = m in (q, q * q)
    if is_power:
        assert torsion_exp == plain and residues == list(range(q))
    else:
        assert torsion_exp > plain and len(residues) < q
    print(f"   q={q} m={m} ({'m a power of q' if is_power else 'm NOT a power of q'}): "
          f"torsion at q = q^{torsion_exp}; without the power = q^{plain}; residues of b^m mod q = {residues}")
print("   the m-th power leaves the torsion at q unchanged exactly when the digit is preserved: PASS")

print("C) fixing residues: rows (v, b) in [0, q)^2, c = (v - b) mod q")
for q in (3, 5):
    rows = [(v, b) for v in range(q) for b in range(q)]

    def count(label):
        return len({label(v, b) for v, b in rows})

    r_c = count(lambda v, b: (v - b) % q)
    r_cy = count(lambda v, b: ((v - b) % q, v))
    r_cb = count(lambda v, b: ((v - b) % q, b))
    r_cby = count(lambda v, b: ((v - b) % q, b, v))
    product = [[1 if ((v - b) % q == c0 and v == v0) else 0 for (v, b) in rows]
               for c0 in range(q) for v0 in range(q)]
    index = math.prod(smith(product))
    assert r_cy == q * r_c and r_cby == r_cb and index == 1
    print(f"   q={q}: rank(c)={r_c}, rank(c,y)={r_cy} (x{r_cy // r_c}); "
          f"rank(c,b)={r_cb}, rank(c,b,y)={r_cby} (x{r_cby // r_cb}); index of the product lattice = {index}")
print("   full rank increase with c alone, none with c and b: PASS")
