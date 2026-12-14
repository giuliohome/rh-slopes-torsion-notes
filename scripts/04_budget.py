"""Check 4. The final budget of the sketch as one torsion identity.

For an injective evaluation map on d pairs of points:

    log volume = (torsion at the counted primes) + (torsion at q) + (torsion at other primes) + log height

With values of m + A base-q digits (log volume <= d (m + A) log q) and multiplicity m at the
counted primes together with a prime excess eps (torsion there >= d m (log q + eps)):

    m eps + (torsion at q + other primes + log height) / d  <=  A log q

Part 1 evaluates the identity on all integers below q^(m+A) (height 1, multiplicity 1).
Part 2 computes where m^xi overtakes sqrt(log m) log q, i.e. where the budget of the
manuscript's sketch closes (eps = m^(-1+xi), A = floor(sqrt(log m))).
"""
import math

from common import primes_upto


def v_factorial(i, p):
    s, k = 0, p
    while k <= i:
        s += i // k
        k *= p
    return s


print("Part 1: all integers in [0, q^(m+A)), evaluation map, height 1")
print(f"{'q,m,A':>8} {'log vol / d':>12} {'share at q':>11} {'other primes':>13} {'cap (m+A) log q':>16} {'log q/(q-1)':>12}")
for q, m, A in ((3, 2, 1), (5, 2, 1), (7, 1, 1)):
    N = q ** (m + A)
    M = N - 1
    d = M * (M + 1) // 2
    log_vol = sum(math.lgamma(i + 1) for i in range(M + 1))  # the determinant is prod i!
    shares = {p: sum(v_factorial(i, p) for i in range(M + 1)) * math.log(p) for p in primes_upto(M)}
    total = sum(shares.values())
    assert abs(total - log_vol) < 1e-6 * max(1.0, log_vol), "identity failed"
    cap = (m + A) * math.log(q)
    assert log_vol / d <= cap
    print(f"{f'{q},{m},{A}':>8} {log_vol / d:>12.4f} {shares[q] / d:>11.4f} {(total - shares[q]) / d:>13.4f} "
          f"{cap:>16.4f} {math.log(q) / (q - 1):>12.4f}")
print("shares add up to log volume exactly, below the cap: PASS")

print()
print("Part 2: threshold where m^xi exceeds sqrt(log m) * log q")
for q in (1009,):
    for xi in (1e-3, 1e-4, 1e-5):
        L = 10.0  # L = log m, fixed point of xi * L = log log q + 0.5 log L
        for _ in range(200):
            L = (math.log(math.log(q)) + 0.5 * math.log(L)) / xi
        print(f"   q={q}, xi={xi:.0e}: needs log m > {L:.3g}, i.e. m with about {L / math.log(10):.3g} decimal digits")
print("the contradiction in the sketch is purely asymptotic.")
