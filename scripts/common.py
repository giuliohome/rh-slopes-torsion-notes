"""Small exact-arithmetic helpers shared by the check scripts (pure Python 3, no dependencies)."""
import math


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def vp(n, p):
    """p-adic valuation of a nonzero integer."""
    n = abs(n)
    k = 0
    while n and n % p == 0:
        n //= p
        k += 1
    return k


def det_int(M):
    """Exact determinant of a square integer matrix (Bareiss, fraction-free)."""
    n = len(M)
    if n == 0:
        return 1
    A = [row[:] for row in M]
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if swap is None:
                return 0
            A[k], A[swap] = A[swap], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def smith(M):
    """Nonzero invariant factors of an integer matrix (list of rows), by elementary operations."""
    A = [r[:] for r in M]
    m, n = len(A), len(A[0])
    res, t = [], 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] != 0 and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        A[t], A[piv[0]] = A[piv[0]], A[t]
        for r in A:
            r[t], r[piv[1]] = r[piv[1]], r[t]
        while True:
            done = True
            for i in range(t + 1, m):
                f = A[i][t] // A[t][t]
                if f:
                    for j in range(t, n):
                        A[i][j] -= f * A[t][j]
                if A[i][t] != 0:
                    A[t], A[i] = A[i], A[t]
                    done = False
            for j in range(t + 1, n):
                f = A[t][j] // A[t][t]
                if f:
                    for i in range(t, m):
                        A[i][j] -= f * A[i][t]
                if A[t][j] != 0:
                    for r in A:
                        r[t], r[j] = r[j], r[t]
                    done = False
            if done:
                bad = None
                for i in range(t + 1, m):
                    for j in range(t + 1, n):
                        if A[i][j] % A[t][t] != 0:
                            bad = (i, j)
                            break
                    if bad:
                        break
                if bad is None:
                    break
                for j in range(t, n):
                    A[t][j] += A[bad[0]][j]
        res.append(abs(A[t][t]))
        t += 1
    return res


def rank_mod(M, q):
    """Rank of an integer matrix modulo a prime q."""
    A = [[x % q for x in r] for r in M]
    rows, cols, r = len(A), len(A[0]), 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if A[i][c] % q), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c], -1, q)
        A[r] = [(x * inv) % q for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] % q:
                f = A[i][c]
                A[i] = [(x - f * y) % q for x, y in zip(A[i], A[r])]
        r += 1
    return r


def half_perimeter(points):
    """Half the perimeter of the convex hull of planar points (a segment counts twice its length)."""
    pts = sorted(set((round(x, 12), round(y, 12)) for x, y in points))
    if len(pts) <= 1:
        return 0.0
    if len(pts) == 2:
        return math.dist(pts[0], pts[1])

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 1e-12:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 1e-12:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    if len(hull) == 2:
        return math.dist(hull[0], hull[1])
    return sum(math.dist(hull[i], hull[(i + 1) % len(hull)]) for i in range(len(hull))) / 2
