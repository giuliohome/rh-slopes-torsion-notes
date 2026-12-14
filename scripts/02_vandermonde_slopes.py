"""Check 2. The "proof of concept" (Vandermonde -> Mertens) as a slope inequality.

Source  : integer polynomials of degree <= M   (rank M+1, slope 0)
Target  : Z^(M+1), the values at M+1 distinct integers
Map     : evaluation; injective, finite index, so height = 1 and
          log volume = sum_p t_p log p   (t_p = exponent of p in the torsion).

Step 1 (finite places, Frobenius): the local basis b_j = t^(j mod p) (t^p - t)^(j div p)
        takes values divisible by p^(j div p), hence t_p >= sum_j floor(j/p).
Step 2 (infinite place, filtration by points): det = product of rank-one pieces
        N_i(y_i) = prod_{k<i} (y_i - y_k), each of size <= H^i, hence log volume <= d log H.
"""
import math
import random

from common import primes_upto, vp

random.seed(9)

# Step 1: divisibility of the local basis at every integer
for p in (2, 3, 5, 7):
    for j in range(30):
        e = j // p
        for y in range(-40, 41):
            assert ((y ** (j % p)) * ((y ** p - y) ** e)) % (p ** e) == 0
print("step 1: b_j(y) is divisible by p^floor(j/p) for every integer y (p = 2, 3, 5, 7): PASS")

# Steps 1-2 on random integer points
trials = 400
for _ in range(trials):
    M = random.randint(2, 9)
    ys = random.sample(range(-60, 61), M + 1)
    det = 1
    pieces = 1
    for i in range(M + 1):
        Ni = 1
        for k in range(i):
            Ni *= ys[i] - ys[k]
        pieces *= Ni
        for k in range(i):
            det *= ys[i] - ys[k]
    assert det == pieces
    H = max(abs(a - b) for a in ys for b in ys)
    d = M * (M + 1) // 2
    assert math.log(abs(det)) <= d * math.log(H) + 1e-9
    for p in primes_upto(M):
        assert vp(det, p) >= sum(j // p for j in range(1, M + 1))
print(f"steps 1-2: torsion bound at every p <= M and volume bound, {trials} random point sets: PASS")

# The inequality on the points 0..M (here det = prod i!)
print()
print(f"{'M':>6} {'prime side':>12} {'log vol / d':>12} {'log M':>8} {'sum log p / p':>14}")
for M in (20, 100, 500, 2000):
    d = M * (M + 1) // 2
    ps = primes_upto(M)
    prime_side = sum(sum(j // p for j in range(1, M + 1)) * math.log(p) for p in ps) / d
    log_vol = sum(math.lgamma(i + 1) for i in range(M + 1)) / d
    mertens = sum(math.log(p) / p for p in ps)
    assert prime_side <= log_vol + 1e-9 <= math.log(M) + 1e-9
    print(f"{M:>6} {prime_side:>12.4f} {log_vol:>12.4f} {math.log(M):>8.4f} {mertens:>14.4f}")
print("prime side <= log volume / d <= log M: PASS")
