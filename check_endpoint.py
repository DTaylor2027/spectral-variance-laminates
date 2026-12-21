"""Verify the diagonal staircase family with exact rational arithmetic.

Run `python3 check_endpoint.py` for n=1,...,10 or `python3 check_endpoint.py 14` for a
longer test. Only the Python standard library is needed. No file I/O.

The construction is described from outside in. Every call returns the three
diagonal effective conductivities as Taylor coefficients of degrees 1 through
4 in z-1. The constant term is always 1. Neither the induction formulas nor
the target moments are used to construct or evaluate the tree.

One budget unit represents a phase-fraction decrement of rho.
The default scale uses all available phase 1. Smaller scales test padding.
"""
from fractions import Fraction as Q
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

AXES = (0, 1, 2)
ONE = ((Q(0),)*4,)*3
PURE_Z = ((Q(1), Q(0), Q(0), Q(0)),)*3


def laminate(left, right, p, normal):
    """Rank-one lamination with left share p. Apply the harmonic correction."""
    assert 0 < p < 1 and normal in AXES
    q = 1-p
    entries = []
    for axis in AXES:
        a, b = left[axis], right[axis]
        coeffs = [p*x+q*y for x, y in zip(a, b)]
        if axis == normal:
            # Subtract p*q*(A-B)^2/(q*A+p*B) through fourth order.
            d1, d2, d3 = (a[r]-b[r] for r in range(3))
            w1, w2 = (q*a[r]+p*b[r] for r in range(2))
            coeffs[1] -= p*q*d1**2
            coeffs[2] -= p*q*(2*d1*d2-w1*d1**2)
            coeffs[3] -= p*q*(d2**2+2*d1*d3-2*w1*d1*d2+(w1**2-w2)*d1**2)
        entries.append(tuple(coeffs))
    return tuple(entries)


def adjusted(v, i, amount):
    return tuple(x+(amount if r == i else 0) for r, x in enumerate(v))


def finish(tensor, spent, g):
    """Isotropize by lamination and add the three exterior coats."""
    assert 0 < spent <= g < 1

    def swap(A, i, j, share):
        B = list(A)
        B[i], B[j] = B[j], B[i]
        return laminate(A, B, share, 3-i-j)

    A = swap(tensor, 0, 1, Q(1, 2))
    A = swap((A[2], A[0], A[1]), 0, 1, Q(1, 3))
    A = swap(A, 1, 2, Q(1, 2))
    assert A[0] == A[1] == A[2]
    assert all(3*A[0][k] == sum(x[k] for x in tensor) for k in range(4))
    v = 1-spent
    d = (g-spent)/3
    if d:
        for axis in AXES:
            A = laminate(A, ONE, (v-d)/v, axis)
            v -= d
    assert v == 1-g and A[0] == A[1] == A[2]
    assert A[0][:2] == (v, -v*g/3)
    q = 3*A[0][2]/(v*g)
    variance = -3*A[0][3]/(v*g)-q**2
    delta = q-g/3
    assert variance >= 0 and delta >= 0
    return g*delta, g*(variance+delta**2)


def small_example(g, t):
    assert isinstance(g, Q) and isinstance(t, Q) and 0 < 12*t <= g < 1
    v = 1-5*t
    A = laminate(PURE_Z, ONE, v, 0)
    B = laminate(PURE_Z, ONE, v, 1)
    T = laminate(A, B, Q(4, 5), 2)
    T = laminate(T, ONE, (1-6*t)/v, 0)
    T = laminate(T, ONE, (1-12*t)/(1-6*t), 2)
    X, Y = finish(T, 12*t, g)
    assert (X, Y) == (22*t*t, 42*t**3)
    assert X**3-6*Y**2 == 64*t**6 > 0


def family(n, g=Q(1, 2), scale=Q(1)):
    """Return the physical (X,Y) for a fixed complement volume fraction g."""
    assert isinstance(n, int) and n >= 1 and isinstance(g, Q) and 0 < g < 1
    assert isinstance(scale, Q) and 0 < scale <= 1
    unit = scale*g/(6*n)

    def fraction(ell):
        assert len(ell) == 3 and min(ell) >= 0 and sum(ell) <= 6*n
        return 1-unit*sum(ell)

    def check(tensor, ell):
        v = fraction(ell)
        assert all(tensor[i][0] == v and tensor[i][1] == -v*unit*ell[i]
                   for i in AXES)
        return tensor

    def coat(tensor, inner, axis, amount):
        assert amount >= 0
        if amount == 0:
            return check(tensor, inner)
        outer = adjusted(inner, axis, amount)
        share = fraction(outer)/fraction(inner)
        return check(laminate(tensor, ONE, share, axis), outer)

    def mix(ell, normal, p, left, right):
        assert 0 <= p <= 1
        if p == 0 or p == 1:
            return check((right if p == 0 else left)(), ell)
        a, b = left(), right()
        assert all(a[i][0] == b[i][0] == fraction(ell) for i in AXES)
        assert a[normal][1] == b[normal][1]
        return check(laminate(a, b, p, normal), ell)

    @lru_cache(None)
    def pair(i, j, k, K, r):
        # k is exhausted. The remaining budgets on i,j are K and r.
        assert sorted((i, j, k)) == list(AXES) and 0 <= r <= K
        ell = adjusted(adjusted((0, 0, 0), i, K), j, r)
        fraction(ell)
        if r == 0:
            return coat(PURE_Z, (0, 0, 0), i, K)
        inner = adjusted(ell, i, -1)
        p = Q(K-r, K-r+1)
        core = mix(inner, k, p, lambda: pair(i, j, k, K, r-1),
                   lambda: pair(j, i, k, K, r-1))
        return coat(core, inner, i, 1)

    def boundary(a, distinguished, ell):
        t = min(a)
        k = a.index(max(a))
        assert sorted(a) == [t, t, n-t]
        r = n-2*t
        if distinguished == k:
            i, j = (u for u in AXES if u != k)
            K = r
            assert ell[k] == 0 and ell[i] == ell[j] == 2*n-t
        else:
            i, j = 3-k-distinguished, distinguished
            K = 2*n-t
            assert ell[k] == n+t and ell[i] == K and ell[j] == r
        budget = adjusted(adjusted((0, 0, 0), i, K), j, r)
        tensor = pair(i, j, k, K, r)
        # Rebuild all pure coats exterior to the pair, in reverse order.
        for u in (j, i, k):
            tensor = coat(tensor, budget, u, ell[u]-budget[u])
            budget = adjusted(budget, u, ell[u]-budget[u])
        return check(tensor, ell)

    @lru_cache(None)
    def early(a, distinguished, pending=-1):
        s = sum(a)
        C = adjusted(a, distinguished, -s)
        ell = tuple(2*n-2*a[j]+C[j] for j in AXES)
        assert sum(C) == 0 and sum(ell) == 6*n-2*s
        fraction(ell)
        if pending >= 0:
            j, pending = pending, -1
        else:
            m, t = max(a), min(a)
            assert sorted(a) == [t, t, m] and m+t <= n
            if m+t == n:
                return boundary(a, distinguished, ell)
            if m > t and a[distinguished] == m:
                j, pending = (u for u in AXES if u != distinguished)
            else:
                j = next(u for u in AXES if u != distinguished and a[u] == m)
        assert j != distinguished and ell[j] >= 2
        k = 3-j-distinguished
        child = adjusted(a, j, 1)
        inner = adjusted(ell, j, -2)
        tensor = mix(inner, k, Q(s, s+1),
                     lambda: early(child, distinguished, pending),
                     lambda: early(child, j, pending))
        return coat(tensor, inner, j, 2)

    tensor = early((0, 0, 0), 0)
    early.cache_clear()
    pair.cache_clear()
    return finish(tensor, 6*n*unit, g)


def verify(n, g=Q(1, 2), scale=Q(1)):
    X, Y = family(n, g, scale)
    rho = scale*g/(6*n)
    assert X == 3*n*(n-1)*rho**2
    assert Y == n*(n-1)*(2*n-1)*rho**3
    if n == 2:
        assert 6*Y**2 == X**3 > 0
    if n > 2:
        assert 6*Y**2 < X**3
        assert Y**2/X**3 == Q(4, 27)+Q(1, 27*n*(n-1))
    return X, Y


if __name__ == "__main__":
    stop = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    if stop < 3:
        raise ValueError("Choose a maximum n of at least 3.")
    for n in range(1, stop+1):
        X, Y = verify(n)
        print("n =", n, "g = 1/2, X =", X, "Y =", Y)
    for frac in (Q(1, 97), Q(2, 3), Q(96, 97)):
        for scale in (Q(1), Q(1, 2), Q(1, 1000)):
            small_example(frac, scale*frac/12)
            verify(5, frac, scale)
    print("All tree, share, isotropization, padding and coefficient checks passed")
