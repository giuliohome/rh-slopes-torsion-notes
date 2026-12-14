"""Check 7. The price of a hidden permutation is a detour through the site that holds it.

The permutation tensor on three sites K (data), S (control), V (output):

        T_n = sum over pi in S_n and Y in [q]^n of   e_Y (at K)  x  e_pi (at S)  x  e_{pi Y} (at V)

Where the group algebra of S_n is split semisimple (characteristic 0, or larger than n),
Wedderburn and Schur-Weyl duality give, up to invertible maps on each leg and a zero part,

        T_n  =  direct sum over partitions lam of n with at most q rows of  <d_lam, d_lam, m_lam>

with d_lam the dimension of the Specht module and m_lam that of the GL_q module. A matrix
multiplication tensor is a product of three wires, so EVERY spectral point F satisfies

        log F(T_n) = ( d(S,K) + d(S,V) ) * n log q + O(log n),

where d is the wire distance of F: the wire from K to V is forced through the control site S.

Checks below:
 A. hook formulas: sum_lam d_lam m_lam = q^n; growth of max_lam d_lam.
 B. brute force: the three flattening ranks of T_n equal sum d_lam^2, q^n, q^n, over a large
    prime field (a proxy for Q) and over F_q itself (the ranks do not depend on the characteristic).
    At the three gauge points this is the detour formula, exactly.
 C. characteristic 2, q = 2: dimensions of the simple modules D^(n-k,k) of S_n (James:
    Specht module = intersection of kernels, simple module = Specht module modulo the radical
    of its form). T_n restricts to <d, d, 1> for every simple constituent of dimension d, so by
    the theorem of Alman-Li-Pratt the edge spectral points over F_2 are at least d^(1+rho).
 D. the two worked examples of the ERH manuscript, read as detours.
"""
import itertools
import math
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


# ---------- A. hook formulas ----------
def partitions(n, max_rows, max_part=None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    if max_rows == 0:
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in partitions(n - first, max_rows - 1, first):
            yield (first,) + rest


def specht_dim(lam):
    n = sum(lam)
    conj = [sum(1 for r in lam if r > c) for c in range(lam[0])] if lam else []
    hooks = 1
    for i, row in enumerate(lam):
        for j in range(row):
            hooks *= (row - j - 1) + (conj[j] - i - 1) + 1
    return math.factorial(n) // hooks


def gl_dim(lam, q):
    lam = list(lam) + [0] * (q - len(lam))
    num = den = 1
    for i in range(q):
        for j in range(i + 1, q):
            num *= lam[i] - lam[j] + j - i
            den *= j - i
    return num // den


print("A) Schur-Weyl bookkeeping")
print(f"{'q':>3} {'n':>4} {'sum d*m = q^n':>15} {'sum d^2':>14} {'log_q(max d)/n':>15}")
table = {}
for q, ns in ((2, (2, 4, 6, 8, 16, 32, 64, 128)), (3, (2, 3, 4, 6, 12, 24, 48))):
    for n in ns:
        lams = list(partitions(n, q))
        ds = [specht_dim(l) for l in lams]
        ms = [gl_dim(l, q) for l in lams]
        assert sum(d * m for d, m in zip(ds, ms)) == q ** n
        table[(q, n)] = sum(d * d for d in ds)
        print(f"{q:>3} {n:>4} {'ok':>15} {table[(q, n)]:>14.6g} {math.log(max(ds), q) / n:>15.4f}")
print("   sum_lam d_lam m_lam = q^n: PASS; the largest block has d = q^(n - o(n))")


# ---------- B. brute-force flattening ranks ----------
def rank_mod_p(rows, p):
    """rank over F_p of a list of sparse rows given as dicts {column: value}."""
    pivots = {}
    rank = 0
    for row in rows:
        row = dict(row)
        while row:
            c = min(row)
            if c not in pivots:
                inv = pow(row[c], -1, p)
                pivots[c] = {k: (v * inv) % p for k, v in row.items()}
                rank += 1
                break
            f = row[c]
            for k, v in pivots[c].items():
                nv = (row.get(k, 0) - f * v) % p
                if nv:
                    row[k] = nv
                else:
                    row.pop(k, None)
    return rank


def flattening_ranks(q, n, p):
    words = list(itertools.product(range(q), repeat=n))
    idx = {w: i for i, w in enumerate(words)}
    N = len(words)
    perms = list(itertools.permutations(range(n)))
    by_pi, by_y, by_z = [], [dict() for _ in range(N)], [dict() for _ in range(N)]
    for a, pi in enumerate(perms):
        row = {}
        for y, w in enumerate(words):
            out = [0] * n
            for i in range(n):
                out[pi[i]] = w[i]
            z = idx[tuple(out)]
            row[y * N + z] = 1
            by_y[y][a * N + z] = 1
            by_z[z][a * N + y] = 1
        by_pi.append(row)
    return rank_mod_p(by_pi, p), rank_mod_p(by_y, p), rank_mod_p(by_z, p)


print()
print("B) flattening ranks of T_n (control leg, data leg, output leg)")
BIG = 1_000_003
for q, n in ((2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4)):
    expected = (table.get((q, n)) or sum(specht_dim(l) ** 2 for l in partitions(n, q)), q ** n, q ** n)
    over_big = flattening_ranks(q, n, BIG)
    over_q = flattening_ranks(q, n, q)
    assert over_big == expected, (q, n, over_big, expected)
    assert over_q == expected, (q, n, over_q, expected)
    print(f"   q={q} n={n}: ranks = {over_big} over a large prime field and over F_{q}; expected {expected}")
print("   ranks = (sum d^2, q^n, q^n) in both characteristics: PASS")
print("   gauge points: log rank = (d(S,K) + d(S,V)) n log q with distances (1,1), (1,0), (0,1)")


# ---------- C. simple modules of S_n in characteristic 2, two-row partitions ----------
def nullspace_gf2(rows, ncols):
    pivots = {}  # pivot column -> row (int), fully reduced
    for r in rows:
        for c, pr in pivots.items():
            if (r >> c) & 1:
                r ^= pr
        if r:
            c = r.bit_length() - 1
            for c2 in list(pivots):
                if (pivots[c2] >> c) & 1:
                    pivots[c2] ^= r
            pivots[c] = r
    basis = []
    for f in range(ncols):
        if f in pivots:
            continue
        v = 1 << f
        for c, pr in pivots.items():
            if (pr >> f) & 1:
                v |= 1 << c
        basis.append(v)
    return basis


def rank_gf2(rows):
    pivots = {}
    rank = 0
    for r in rows:
        while r:
            c = r.bit_length() - 1
            if c in pivots:
                r ^= pivots[c]
            else:
                pivots[c] = r
                rank += 1
                break
    return rank


def simple_dim_char2(n, k):
    """dim of D^(n-k,k) over F_2 (k < n/2), and dim of the Specht module."""
    subsets = list(itertools.combinations(range(n), k))
    col = {s: i for i, s in enumerate(subsets)}
    rows = []
    for i in range(k):
        acc = {}
        for s in subsets:
            bit = 1 << col[s]
            for sub in itertools.combinations(s, i):
                acc[sub] = acc.get(sub, 0) | bit
        rows.extend(acc.values())
    basis = nullspace_gf2(rows, len(subsets))
    gram = []
    for a in basis:
        g = 0
        for j, b in enumerate(basis):
            if bin(a & b).count("1") & 1:
                g |= 1 << j
        gram.append(g)
    return rank_gf2(gram), len(basis)


print()
print("C) characteristic 2, alphabet q = 2: simple modules D^(n-k,k)")
print(f"{'n':>4} {'best k':>7} {'max dim D':>10} {'log2(max dim D)/n':>18} {'spin-type dim, k=(n-1)//2':>26}")
NMAX = 14
for n in range(3, NMAX + 1):
    best = (0, None)
    last = None
    for k in range(0, (n - 1) // 2 + 1):
        d, specht = simple_dim_char2(n, k)
        assert specht == math.comb(n, k) - (math.comb(n, k - 1) if k else 0)
        if k == 1:
            assert d == (n - 1 if n % 2 else n - 2)
        if d > best[0]:
            best = (d, k)
        last = d
    print(f"{n:>4} {best[1]:>7} {best[0]:>10} {math.log2(best[0]) / n:>18.4f} {last:>26}")
print("   Specht dimensions and the known values dim D^(n-1,1) = n-1 (n odd), n-2 (n even): PASS")
char2_dims = {}
for n in range(3, NMAX + 1):
    for k in range(0, (n - 1) // 2 + 1):
        char2_dims[(n, n - 2 * k)] = simple_dim_char2(n, k)[0]


# ---------- C'. the same dimensions as multiplicities of SL_2 tilting modules, for large n ----------
def tilting_character(m, cache={}):
    """character of the indecomposable SL_2 tilting module T(m) in characteristic 2, as {weight: multiplicity}."""
    if m in cache:
        return cache[m]
    if m == 0:
        res = {0: 1}
    elif m == 1:
        res = {1: 1, -1: 1}
    elif m == 2:
        res = {2: 1, 0: 2, -2: 1}
    else:
        b = 0 if m % 2 else 1                 # m = 2a + 1 + b, Donkin's tensor product formula
        a = (m - 1 - b) // 2
        head, twisted = tilting_character(1 + b), tilting_character(a)
        res = {}
        for w1, c1 in head.items():
            for w2, c2 in twisted.items():
                res[w1 + 2 * w2] = res.get(w1 + 2 * w2, 0) + c1 * c2
    cache[m] = res
    return res


def tilting_multiplicities(n):
    """multiplicities of T(r) in the n-th tensor power of the natural module, characteristic 2."""
    coeff = {n - 2 * j: math.comb(n, j) for j in range(n + 1)}
    mult = {}
    for r in range(n, -1, -2):
        m = coeff.get(r, 0)
        mult[r] = m
        if m:
            for w, c in tilting_character(r).items():
                coeff[w] -= m * c
    assert all(v == 0 for v in coeff.values())
    return mult


print()
print("C') multiplicities of tilting modules = dimensions of simple modules (characteristic 2)")
for n in range(3, NMAX + 1):
    mult = tilting_multiplicities(n)
    for r in range(1, n + 1):
        if (n - r) % 2 == 0:
            assert mult[r] == char2_dims[(n, r)], (n, r, mult[r], char2_dims[(n, r)])
print(f"   the tilting multiplicities reproduce every dimension computed in C for n <= {NMAX}: PASS")
print(f"{'n':>6} {'best r = n - 2k':>16} {'log2(max dim D)/n':>18} {'char 0: log2(max d)/n':>22}")
for n in (16, 64, 256, 1024, 4096):
    mult = tilting_multiplicities(n)
    r_best = max((r for r in mult if r > 0), key=lambda r: mult[r])
    d0 = max(math.comb(n, k) - (math.comb(n, k - 1) if k else 0) for k in range(n // 2 + 1))
    print(f"{n:>6} {r_best:>16} {math.log2(mult[r_best]) / n:>18.4f} {math.log2(d0) / n:>22.4f}")
print("   in characteristic 2 the largest simple constituent still has dimension 2^(n - o(n))")


# ---------- D. the two worked examples of the manuscript, as detours ----------
print()
print("D) the manuscript's examples as detours")
O, V = (0.0, 0.0), (-1.0, 1.0)
detour_1 = math.dist(O, O) + math.dist(O, V)          # data and control at O, output at V
nearest_control = (-1.0, 0.0)                          # the control label is available on [-T, T] x {0}
detour_2 = math.dist(V, nearest_control)               # data already at V: only the control has to arrive
assert abs(detour_1 - math.sqrt(2)) < 1e-12 and abs(detour_2 - 1.0) < 1e-12
print(f"   data and control at O, output at V = (-1,1): detour = {detour_1:.6f} = sqrt(2)")
print(f"   data already at V, control on the axis: distance to the control locus = {detour_2:.6f}")
print("   both agree with the values in the manuscript (reflected distance sqrt(2); gain 1): PASS")
