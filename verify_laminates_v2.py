"""Verification companion for Spectral variance in three-dimensional hierarchical laminates.

Based on AIRR ARR-2026-2QKMHWYAZA9Q0SQG v1, Appendices A-E.
Run with Python 3.12 and SymPy 1.14.0, with assertions enabled.
Checks cover exact algebra and signs. The contour argument, field equations
and variational principle are analytic steps outside the scope of the script.
"""

from math import comb

import sympy as s

if not __debug__:
    raise RuntimeError("Use an interpreter with assertions enabled")

Q = s.Rational
THETA = Q(717, 500)
SCORE_LIMIT = Q(863823, 3250000)


def eq(a, b):
    assert s.cancel(a - b) == 0


def hurwitz(D, z):
    """Test positivity of all leading principal Hurwitz minors."""
    c = s.Poly(D, z).all_coeffs()
    n = len(c) - 1
    assert c[0] == 1

    def entry(i, j):
        k = 2*j - i + 1
        return c[k] if 0 <= k <= n else 0

    H = s.Matrix(n, n, entry)
    assert all(H[:j, :j].det() > 0 for j in range(1, n+1))


def slit(A, B, parity, z):
    """Use the imaginary part divided by frequency for parity 1, real part for 0."""
    t = s.Symbol("w2")
    hurwitz(A, z)
    hurwitz(B, z)
    C = s.expand(A * B.subs(z, -z))
    m = int(s.degree(C, z)) // 2
    p = sum(C.coeff(z, 2*i+parity)*(-t)**i for i in range(m+1))
    P = s.Poly(p, t)
    assert P.eval(0) > 0 and P.count_roots(0, s.oo) == 0
    lo = sum(u*t**i*(2+2*t)**(m-i)
             for i, u in enumerate(P.all_coeffs()[::-1]))
    for f in [lo, p.subs(t, t+Q(1, 2))]:
        assert min(s.Poly(f, t).all_coeffs()) > 0


def inner(a, b, c, e, z):
    """Inner products. Compute the residue via the Bezout identity and Cramer's rule."""
    m, n = int(s.degree(b, z)), int(s.degree(e, z))
    cc = s.expand(a * c.subs(z, -z))
    ee = s.expand(e.subs(z, -z))

    def entry(i, j):
        D, k = (ee, i-j) if j < m else (b, i-j+m)
        return D.coeff(z, k) if k >= 0 else 0

    L = s.Matrix(m+n, m+n, entry)
    det = L.det(method="domain-ge")
    assert det != 0
    L[:, m-1] = s.Matrix([cc.coeff(z, i) for i in range(m+n)])
    return s.cancel(L.det(method="domain-ge") / det)


def gram(a, b, c, e, z):
    """Inner products. Solve the companion Sylvester equation independently."""
    def realize(U, D):
        m = int(s.degree(D, z))
        row = s.Matrix(1, m, lambda i, j: U.coeff(z, j))

        def entry(i, j):
            if i == m-1:
                return -D.coeff(z, j)
            return int(i+1 == j)

        return row, s.Matrix(m, m, entry), s.eye(m)[:, -1]

    C, A, v = realize(a, b)
    D, B, w = realize(c, e)
    m, n = A.rows, B.rows
    h = s.symbols("h:"+str(m+n-1))
    X = s.Matrix(m, n, lambda i, j: (-1)**i*h[i+j])
    Z = A*X + X*B.T + v*w.T
    assert Z[:-1, :-1] == s.zeros(m-1, n-1)
    M, rhs = s.linear_eq_to_matrix(list(Z[-1,:])+list(Z[:-1, -1]), h)
    sol = M.inv(method="DM") * rhs
    return s.cancel((C*X*D.T)[0].xreplace(dict(zip(h, sol))))


def both(a, b, c, e, z):
    """Require agreement of the two exact H^2 inner products."""
    for num, den in ((a, b), (c, e)):
        assert s.degree(num, z) < s.degree(den, z)
        assert s.Poly(den, z).LC() == 1
    U = inner(a, b, c, e, z)
    eq(U, gram(a, b, c, e, z))
    return U


def check_matrix_threshold():
    t = s.Symbol("t")
    for j in (1, 2, 3):
        assert Q(1, j)-Q(1, 3) <= THETA*(Q(1, j*j)-Q(1, 9))
    crit = s.Poly(THETA*(2*t**3-Q(1, 9))-6*(t-Q(1, 3))**2, t)
    assert crit.discriminant() < 0 and crit.eval(Q(1, 2)) > 0


def check_centered_moment():
    """Centered variance. Check both the original and revised lower coefficients."""
    z, u, r = s.symbols("z u r", real=True)
    A = z**4 + Q("2.6")*z**3 + 4*z**2 + Q("2.6")*z + Q(".3")
    B = z**3 + Q("3.6")*z**2 + Q("6.2")*z + Q("4.8")
    slit(A, B, 1, z)
    T = s.expand(A+u*B)
    N = s.expand((u-r)*B + A - (z-1)*B)
    F = s.cancel(2*u*both(N, T, N, T, z))
    F0 = s.cancel(F.subs(u, r))
    slope = s.cancel(F.diff(u).subs(u, r))
    K = s.cancel((F-F0-(u-r)*slope)/(u-r)**2)
    assert s.limit(K, u, s.oo) == 1
    assert s.limit(r*F0, r, s.oo) == Q(22253, 11680)
    assert s.limit(K.subs(u, Q(47, 100)), r, s.oo) == Q(5087208701, 3095882651)
    for target, cut in [(Q(1, 5), Q(47, 100)), (Q(10007, 50000), Q(187, 400))]:
        check_gap(F0, K, u, r, target, cut)
    check_optimum(F0, K, u, r)


def check_gap(F0, K, u, r, target, cut):
    """Check 0 < x < target and u >= 0 by two changes of variable."""
    x, v, w = s.symbols("x v w")
    alpha = Q(71, 200)
    rho = (Q(1, 3)+x*x)/(alpha*x)
    lhs = x*(2*(alpha-x)/THETA + 2*(alpha-x)**3)
    gap = s.cancel(lhs-(alpha**2*F0+x*(target-x)*K).subs(r, rho))
    num, den = gap.as_numer_denom()
    if den.subs({x: Q(1, 10), u: 1}) < 0:
        num, den = -num, -den
    for poly in (num, den):
        assert poly != 0
        while poly.subs(x, 0) == 0:
            poly = s.cancel(poly/x)
        # Use x = target*v/(1+v), clearing the positive denominator.
        coeffs = s.Poly(poly, x).all_coeffs()[::-1]
        degree = len(coeffs)-1
        transformed = sum(c*v**i*((1+v)/target)**(degree-i)
                          for i, c in enumerate(coeffs))
        for quartic in s.Poly(transformed, v).all_coeffs():
            values = s.Poly(quartic, u).all_coeffs()[::-1]
            assert len(values) == 5
            # Cover both [0, cut] and [cut, infinity) by positive coefficients.
            lower = sum(c*(cut*w)**i*(1+w)**(4-i) for i, c in enumerate(values))
            upper = quartic.subs(u, cut+w)
            for part in (lower, upper):
                signs = s.Poly(part, w).all_coeffs()
                assert len(signs) == 5 and min(signs) > 0


def intervals(poly, t):
    """Subdivide until all transformed coefficients are positive on each interval."""
    c = s.Poly(poly, t, domain="ZZ").all_coeffs()[::-1]
    n = len(c)-1

    def visit(j, h):
        assert h <= 2**20
        val = [0]*(n+1)
        for i, a in enumerate(c):
            for ell in range(i+1):
                b = a*h**(n-i)*comb(i, ell)*j**(i-ell)*(j+1)**ell
                for v in range(n-i+1):
                    val[ell+v] += b*comb(n-i, v)
        if min(val) > 0:
            return [(Q(j, h), Q(j+1, h))]
        return visit(2*j, 2*h)+visit(2*j+1, 2*h)

    return visit(0, 1)


def check_two_readings():
    """Two readings. Check the rational identity and the exact subdivision."""
    z, t = s.symbols("z t", real=True)

    def polynomial(text):
        return sum(Q(c)*z**i for i, c in enumerate(text.split()))

    A = polynomial(".000581 .029315 .367436 .99596 1.619438 1.431348 1")
    B = polynomial(".015543 .549362 1.717361 3.037562 3.368192 2.431348 1")
    R = polynomial("-.002035 -.212059 -.448697 -.438454 -.394352 -.082279")
    q, d, k, L = map(Q, [".182126", ".058545", "2.626", "11.095"])
    p = q-d
    b = Q(1, 2)-3*p
    assert L*b > THETA
    slit(A, B, 0, z)
    P = s.expand((z+p/d)*B + R)
    hurwitz(P, z)
    u = t/d
    a2 = s.expand(z*(A-B)+(u-p/d)*B-R)
    b2 = s.expand(z*A+u*B)
    eq(d*P*z*A/(B*b2)-d*z-p+t, d*(R/B+u*a2/b2))

    E = both(R, B, R, B, z)
    J = both(R, B, a2, b2, z)
    M = s.cancel(u*both(a2, b2, a2, b2, z))
    for v in [E, J, M]:
        assert v.as_numer_denom()[1].subs(t, 0) != 0
    F = (3*p**2-p+t/2-b**2/3+L*b**3/9
         -L*(9*d**3*E+Q(3, 2)*d**2*(M+2*J)))

    def reading(h):
        return 1+h/2-h*h/(12*(1+h*t))

    S = (Q(841, 25)*reading(Q(24))+10201*reading(-Q(24, 25)))/16900
    C = Q(4321, 16250)
    D = Q(24, 325)*(t-Q(1, 5))**2/((t+Q(1, 24))*(Q(25, 24)-t))
    eq(C-S, D)
    eps = Q(116, 10**6)
    num, den = s.cancel(D+Q(24, 325)*F/k-eps).as_numer_denom()
    if den.subs(t, 0) < 0:
        num, den = -num, -den
    partitions = [intervals(poly, t) for poly in (num, den)]
    assert tuple(map(len, partitions)) == (17, 5)
    endpoints = {x for intervals_list in partitions for pair in intervals_list for x in pair}
    assert sorted(1024*x for x in endpoints) == [
        0, 1, 2, 4, 8, 16, 20, 24, 32, 64, 128, 192, 208, 224, 256, 384, 512, 1024]
    assert C-eps == SCORE_LIMIT


def check_polynomial():
    """Second branch. Verify the explicit polynomial coefficients."""
    # Subtract the value and the linear term at the mean before averaging.
    t, q, d, e = s.symbols("t q d e")
    D = d+e
    base = q+e
    H = (t*(t-q)**2 + D*(t-q+d)**2)/(t+e)
    slope = s.diff(H, t).subs(t,q)
    eq(H - H.subs(t,q) - (t-q)*slope, (t-q)**2*(
        1 + d*(1-2*D/base+D*d/base**2)/(t+e)))
    x, z = s.symbols("x z")
    c = Q(3, 10)-2*x/5
    h = 1-10*x/3
    u = 2*h/5
    v = c+x
    m = u+v
    Q0 = Q(1, 3)+x*x+x*u
    J = (25*c/18+2*c**3-2*h*m/5)*Q0-m*v**2
    poly = 28125000*(1+z)**5*J.subs(x, 3*z/(10+10*z))
    assert s.Poly(s.cancel(poly), z).all_coeffs() == [
        5037, 466951, 1369255, 1321050, 432250, 15625]


def check_family():
    """Isotropic family. Recover the spectral mean and variance to fourth order."""
    g, a, h = s.symbols("g a h")
    f = 1-g
    v = 1-3*a
    T = 1+v*h/(1+3*a*h/2)
    N = 1+v*h
    core = (2*T+N)/3
    response = 1+f/(v/(core-1)+g/3-a)
    eq(f/(response-1), 1/h+g/3-a*a*h/(2+a*h))
    poly = s.series(response, h, 0, 5).removeO().expand()
    q = 3*poly.coeff(h, 3)/(f*g)
    V = -3*poly.coeff(h, 4)/(f*g)-q*q
    eq(q, g/3+3*a*a/(2*g))
    eq(V, 3*a**3/(4*g)-9*a**4/(4*g*g))


def check_slice_energy():
    """Slice estimate. Verify the trial-field energy with actual slice average alpha."""
    w, a, alpha, lam = s.symbols("w a alpha lam")
    p_star = (Q(1, 2)-w*a)/(1-w)
    p_actual = (Q(1, 2)-w*alpha)/(1-w)
    H = s.cancel(1/(w/(1+a/lam)+(1-w)/(1+p_star/lam)))
    high, low = s.cancel(H/(1+a/lam)), s.cancel(H/(1+p_star/lam))
    eq(w*high+(1-w)*low, 1)
    eq(p_star-a, (Q(1, 2)-a)/(1-w))
    energy = w*(1+alpha/lam)*high**2 + (1-w)*(1+p_actual/lam)*low**2
    # For 0 < w < 1, lam > 0 and 0 <= alpha <= a < 1/2,
    # p_star > a implies high > low > 0 and the deficit is nonnegative.
    eq(H-energy, w*(a-alpha)*(high**2-low**2)/lam)


def check_slice_example():
    """Slice estimate. Check the square identity, signs and numerical exclusion."""
    t = s.Symbol("t")
    w, a, y = Q(".15"), Q(".004987"), Q(".039036")
    d = 2*(1-25*y)/(1+25*y*y)
    U, V = 1-d, 1+y*d
    lam = (1-U**2)/24
    p = (Q(1, 2)-w*a)/(1-w)
    M_star = 2*(1/(w/(1+a/lam)+(1-w)/(1+p/lam))-1)
    G, u, m = Q(576, 25), Q(1, 5), Q(1, 6)
    left, right = -Q(1, 24), Q(25, 24)
    b = (right*(right-u)*V-left*(left-u)*U)/(right-left)
    c = left*(left-u)*U-b*left
    P = 1+G*t*(1-t)
    k = -(b*(1-lam*M_star)+c*M_star)/(P.subs(t, -lam)*M_star+G*(1+lam-m))
    R = b*t+c+k*P
    D0 = -R.subs(t, -lam)**2/P.subs(t, -lam)
    A, B = (-R.subs(t, 0)**2-D0)/lam, ((G*k)**2-1)/G
    eq(t*(t-u)**2*(t+lam)-R**2, P*((A+B*t)*(t+lam)+D0))
    assert 0 < lam < Q(1, 24) and D0 < 0 and 0 < p < 1
    assert Q(82944, 8125)*(A+B*m+D0*M_star) > Q("0.0001160226")
    assert R.subs(t, 0) > 0 and R.subs(t, m) < 0 and R.subs(t, 1) > 0
    eq(b+k*G*(1+lam-m)+R.subs(t, -lam)*M_star, 0)
    assert Q("0.0001160226") > Q(4321, 16250)-SCORE_LIMIT


def check_optimum(F0, K, t, r):
    """Sharp coefficient for the fixed transfer and pointwise comparison only."""
    x = s.Symbol("x")
    theta = THETA
    alpha = Q(71, 200)
    rho = (Q(1,3)+x*x)/(alpha*x)
    lhs = x*(2*(alpha-x)/theta+2*(alpha-x)**3)
    chi = s.Symbol("candidate")
    D0 = s.cancel(s.limit(K,r,s.oo))
    h = s.limit(r*F0,r,s.oo)
    n0 = 2*alpha/theta+(2-3*h)*alpha**3
    assert h==Q(22253,11680)
    eq(D0,(70080*t**4+188428*t**3+229311*t**2+155051*t)/
          (70080*t**4+118348*t**3+138995*t**2+81250*t+4563))
    assert n0==Q(22034053706387,66996480000000)
    # Even using the best possible matrix constant cannot reach 0.2002 here.
    m = Q(211,250)
    floor = 6*(m-Q(1,3))**2/(2*m**3-Q(1,9))
    assert (2*alpha/floor+(2-3*h)*alpha**3)/D0.subs(t,Q(".47")) < Q(".2002")
    M = s.cancel(D0.diff(t)).as_numer_denom()[0]
    assert [s.sign(a) for a in s.Poly(M,t).all_coeffs()]==[-1]*5+[1,1]
    rlo,rhi = Q(46754079710,10**11),Q(46754079711,10**11)
    assert M.subs(t,rlo)>0>M.subs(t,rhi)
    dn,dd = D0.as_numer_denom()
    assert min(s.Poly(dn,t).all_coeffs())>=0 and min(s.Poly(dd,t).all_coeffs())>0
    clo,chi_hi = Q(2001456494,10**10),Q(2001456496,10**10)
    assert clo<n0*dd.subs(t,rlo)/dn.subs(t,rhi)<n0*dd.subs(t,rhi)/dn.subs(t,rlo)<chi_hi
    cmax = Q(200147,1000000)
    assert Q(1,5)<clo<chi_hi<cmax<alpha
    gap = s.cancel(lhs-(alpha**2*F0+x*(chi-x)*K).subs(r, rho))
    num,den = gap.as_numer_denom()
    if den.subs({x:Q(1,10), t:1}) < 0: num,den=-num,-den
    assert s.degree(num,chi)==1 and s.degree(den,chi)==0
    assert num.subs(x,0)==0
    num = s.cancel(num/x)
    eq(num.subs(x,0),den.subs(x,0)*(n0-chi*D0))
    assert s.degree(num,x)==19 and s.degree(den,x)==16
    # The v^0 term of the numerator is nonnegative by the maximization
    # above. Check all other terms at both ends of the affine c interval.
    for poly in [num,den]:
        terms = s.Poly(poly, x).all_coeffs()[::-1]
        m = len(terms)-1
        P = sum(c*x**i*((1+x)/cmax)**(m-i) for i, c in enumerate(terms))
        cut = Q(187,400)
        assert s.degree(P,x)==m
        for idx,c in enumerate(s.Poly(P,x).all_coeffs()):
            if idx == m and poly == num:
                continue
            for tau in [Q(1,5),cmax]:
                ct = c.subs(chi,tau)
                coeff = s.Poly(ct, t).all_coeffs()[::-1]
                assert len(coeff) == 5
                lo = sum(u*(cut*t)**i*(1+t)**(4-i) for i, u in enumerate(coeff))
                hi = ct.subs(t, cut+t)
                for part in [lo, hi]:
                    signs = s.Poly(part, t).all_coeffs()
                    assert len(signs) == 5 and min(signs) > 0
    print('Fixed transfer optimum rigorously enclosed in (0.2001456494, 0.2001456496)')


def check_coating_blocks():
    """Formal expansions, skew bound, and extremal block types."""
    h, g, q, V = s.symbols("h g q V")
    delta = q-g/3
    response = h-g*h**2/3+g*q*h**3/3-g*(q*q+V)*h**4/3
    inv = s.series(1/response,h,0,3).removeO()
    eq(inv, 1/h+g/3-g*delta*h/3+g*(V+delta**2)*h**2/3)
    b = s.symbols("b1 b2 b3")
    D = sum(b)
    a = D/3
    sigma = sum((bi-a)**2 for bi in b)
    cost = sum(bi*(bi-a)**2 for bi in b)
    eq(cost, 5*D*sigma/6-D**3/9+3*s.prod(b))
    # Check the reciprocal series by multiplication in powers of 1/A.
    mean_series = sum(1-bi*h+bi**2*h**2-bi**3*h**3 for bi in b)/3
    inverse = 1+a*h-sigma*h**2/3+cost*h**3/3
    product = s.Poly(s.expand(mean_series*inverse),h)
    assert [product.nth(i) for i in range(4)] == [1,0,0,0]
    skew = sum((bi-a)**3 for bi in b)
    vandermonde = (b[0]-b[1])*(b[1]-b[2])*(b[2]-b[0])
    eq(sigma**3-6*skew**2, 2*vandermonde**2)
    eq(cost, D*sigma/3+skew)
    for triple, factor in [((1,0,0), 2), ((1,1,0),1)]:
        at = dict(zip(b, triple))
        eq(6*cost.subs(at)**2, factor**2*sigma.subs(at)**3)
    t = s.Symbol("t")
    ratio = 6*(t-Q(1,3))**2/(2*t**3-Q(1,9))
    eq(ratio.diff(t), -12*(t-Q(1,3))*(t**3-t**2+Q(1,9))/(2*t**3-Q(1,9))**2)
    print("Coating expansions and cubic identities passed")


def check_slice_search():
    """Return the selected rational parameter and its certified score gap."""
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    Q, cancel = s.Rational, s.cancel
    t, y, contrast = s.symbols("t y contrast")
    w, a = Q(".15"), Q(".004987")
    p = (Q(1, 2) - w*a)/(1 - w)
    v = w*p + (1 - w)*a
    m, u, G, scale = Q(1, 6), Q(1, 5), Q(576, 25), Q(82944, 8125)
    assert 0 < a < Q(1, 2) < p < 1
    bound = (contrast + 2*a*p)/(contrast*(contrast + v))
    H = 1/(w/(1 + a/contrast) + (1 - w)/(1 + p/contrast))
    assert cancel(2*(H - 1) - bound) == 0

    # On [1/50, 1/25) the parameter d decreases from 100/101 to zero.
    left, right = Q(1, 50), Q(1, 25)
    d = 2*(1 - 25*y)/(1 + 25*y**2)
    U, V = 1 - d, 1 + y*d
    lam = cancel((1 - U**2)/24)
    M = cancel(bound.subs(contrast, lam))
    ell, r = -Q(1, 24), Q(25, 24)
    P = 1 + G*t*(1 - t)
    b = cancel((r*(r - u)*V - ell*(ell - u)*U)/(r - ell))
    c = cancel(ell*(ell - u)*U - b*ell)
    k = cancel(-(b*(1 - lam*M) + c*M)/(P.subs(t, -lam)*M + G*(1 + lam - m)))
    R = b*t + c + k*P
    D = cancel(-R.subs(t, -lam)**2/P.subs(t, -lam))
    A = cancel((-R.subs(t, 0)**2 - D)/lam)
    B = cancel(((G*k)**2 - 1)/G)
    assert cancel(t*(t-u)**2*(t+lam) - R**2 - P*((A+B*t)*(t+lam)+D)) == 0
    assert cancel(b + k*G*(1 + lam - m) + R.subs(t, -lam)*M) == 0

    # Isolate the unique maximizer and certify rounding to six decimal places.
    gap = cancel(scale*(A + B*m + D*M))
    slope = cancel(gap.diff(y))
    lo, hi = Q(".039036"), Q(".0390365")
    assert s.Poly(slope.as_numer_denom()[0], y).count_roots(left, right) == 1
    assert slope.subs(y, lo) > 0 > slope.subs(y, hi)
    for expr in (R.subs(t, 0), -R.subs(t, m), R.subs(t, 1)):
        f = cancel(expr)
        assert f.subs(y, lo) > 0
        assert s.Poly(f.as_numer_denom()[0], y).count_roots(lo, hi) == 0
    assert D.subs(y, lo) < 0
    assert gap.subs(y, lo) > Q(".0001160226")

    # Let h and j be the sum and product of the two support points.
    # The proof gives tangency at s0. Check the resulting numerator identity.
    h, j, s0 = s.symbols("h j s0")
    numerator = s.expand((contrast + 2*a*p)*(contrast**2 + h*contrast + j) - contrast*(contrast + v)*(contrast + h - m))
    leading = m + 2*a*p - v
    assert leading > 0
    tangent = numerator.subs(contrast, s0) + (contrast - s0)*numerator.diff(contrast).subs(contrast, s0)
    assert s.expand(numerator - tangent - leading*(contrast - s0)**2) == 0
    return lo, gap.subs(y, lo)


def check_endpoint_identities():
    """Section 8. Short certificate and the identities in the induction."""
    h, t, n, K, r, a = s.symbols("h t n K r a")
    P = h/(1+5*t*h)
    L, J = (4*P+h)/5, (P+4*h)/5
    response = (L/(1+t*L)+J+h/(1+6*t*h))/3
    eq(s.series(1/response, h, 0, 3).removeO(),
       1/h+4*t-Q(22, 3)*t**2*h+14*t**3*h**2)
    eq((22*t**2)**3-6*(42*t**3)**2, 64*t**6)
    w = (K-r)/(K-r+1)
    eq(w*K+(1-w)*(r-1), K-1)
    eq(w*(r-1)+(1-w)*K, r)
    eq(w*(1-w)*(K-r+1)**2, K-r)
    eq(K**3+(r-1)**3-(K-1)**3-r**3, 3*(K+r-1)*(K-r))
    C = K*r-r*(r+1)/2
    D = K*(K-1)*r+r*(r+1)/2-r*(r+1)*(2*r+1)/6
    eq(C-C.subs(r, r-1), K-r)
    eq(D-D.subs(r, r-1), (K+r-1)*(K-r))
    assert C.subs(r, 0) == D.subs(r, 0) == 0

    def u(x, m):
        return -2*x*x+2*x+4*x*m

    def z(x, m):
        return 2*(x**3-x)/3-2*x*x*m

    eq(u(a+1, a)-u(a, a), 0)
    eq(z(a+1, a)-z(a, a), -2*a*a)
    A = [n-t, t, t]
    for d in (0, 1):
        m = [x-int(j == d)*sum(A) for j, x in enumerate(A)]
        b = [2*n-2*x+y for x, y in zip(A, m)]
        sub = {r: n-2*t, K: n-2*t if d == 0 else 2*n-t}
        U = sum(y*y for y in m)+2*C.subs(sub)
        W = sum(x*y*y for x, y in zip(b, m))-2*m[0]*C.subs(sub)+D.subs(sub)
        eq(U, 3*n*(n-1)+sum(u(x, y) for x, y in zip(A, m)))
        eq(W-n*U, -n**3+n+sum(z(x, y) for x, y in zip(A, m)))
    X = 3*n*(n-1)
    Y = n*X-n**3+n
    eq(Y, n*(n-1)*(2*n-1))
    eq(Y**2/X**3, Q(4, 27)+1/(27*n*(n-1)))
    print("Short counterexample, pair recursion and both boundary identities passed")


def check_three_transfers():
    z, u, x, r, v = s.symbols("z u x r v", real=True)
    theta = THETA
    target = Q(23, 100)
    # Endpoints and parameters in hundredths, in the order given in Section 6.
    rows = [
        # L   U   alpha r1    r2  j1   j2   b0   b1   b2
        (0,   4,   43,   73,  -34, 234, 157, 500, 611, 385),
        (4,  11,   44,   62,  -45, 250, 183, 534, 648, 430),
        (11, 23,   48,   41,  -70, 348, 251, 644, 837, 599),
    ]


    def positive(p, t):
        """Strict positivity on the closed positive half-axis."""
        P = s.Poly(p, t, domain=s.QQ)
        assert P.eval(0) > 0 and P.count_roots(0, s.oo) == 0


    def hurwitz(p):
        """Check a monic polynomial for all r >= 3 by leading minors."""
        coeff = s.Poly(p, z).all_coeffs()
        assert coeff[0] == 1
        m = len(coeff) - 1

        def entry(i, j):
            k = 2*j - i + 1
            return coeff[k] if 0 <= k <= m else 0

        H = s.Matrix(m, m, entry)
        for i in range(1, m + 1):
            det = H[:i, :i].det().subs(r, r + 3)
            assert min(s.Poly(det, r).all_coeffs()) > 0


    def norm2(N, T):
        """Return twice the squared H2 norm. Verify the Gramian identity."""
        m = int(s.degree(T, z))
        coeff = s.Poly(T, z).all_coeffs()
        assert coeff[0] == 1 and s.degree(N, z) < m
        if m == 4:
            _, a, b, c, d = coeff
            h = a*b*c - a*a*d - c*c
            W = s.Matrix([[(a*b-c)/d, 0, -a, 0],
                          [0, a, 0, -c],
                          [-a, 0, c, 0],
                          [0, -c, 0, b*c-a*d]])
        else:
            assert m == 3
            _, a, b, c = coeff
            h = a*b-c
            W = s.Matrix([[a/c, 0, -1], [0, 1, 0], [-1, 0, b]])
        A = s.zeros(m)
        A[:-1, 1:] = s.eye(m-1)
        A[-1, :] = -s.Matrix(coeff[:0:-1]).T
        e = s.eye(m)[:, -1]
        assert all(s.cancel(w) == 0 for w in A*W+W*A.T+2*h*e*e.T)
        n = s.Matrix([s.expand(N).coeff(z, i) for i in range(m)])
        exact = s.cancel((n.T*W*n)[0]/h)
        eq(exact, 2*both(s.expand(N), s.expand(T), s.expand(N), s.expand(T), z))
        return exact


    def rectangle(P, lo, hi):
        """Each transformed coefficient is a positive univariate polynomial."""
        poly = s.Poly(P, x)
        m = poly.degree()
        transformed = sum(c*(lo+hi*v)**i*(1+v)**(m-i)
                          for i, c in enumerate(poly.all_coeffs()[::-1]))
        coeffs = s.Poly(transformed, v).all_coeffs()
        assert len(coeffs) == m + 1
        for c in coeffs:
            positive(c, u)
        return m, s.degree(P, u)


    def verify(row):
        lo, hi, alpha, r1, r2, j1, j2, b0, b1, b2 = [Q(a, 100) for a in row]
        assert 0 <= lo < hi <= target < alpha
        assert Q(1, 3) > 3*alpha*hi  # r > 3
        B = z**3 + b2*z**2 + b1*z + b0
        C = z**3 + (b2-1)*z**2 + (b1-b2+j2)*z + b0-b1+j1
        D = r1+r2*z
        for p in (B, C, (z+r-1)*C+r*D):
            hurwitz(p)
        even = s.expand(C*B.subs(z, -z))
        positive(sum(even.coeff(z, 2*i)*(-u)**i for i in range(4)), u)

        T = z*C+u*B
        N = u*((u-r)*B+z*C-(z-1)*B)+r*z*D
        assert s.expand(N-((z+r-1)*C+r*D)*z+(z+r-1-u)*T) == 0
        F = norm2(N, T)
        M = norm2(r*D, C)
        assert s.cancel(F.subs(u, 0)-M) == 0
        H = s.cancel((F-M)/u)
        H0 = s.cancel(H.subs(u, r))
        slope = s.cancel(H.diff(u).subs(u, r))
        K = s.cancel((H-H0-(u-r)*slope)/(u-r)**2)
        assert s.limit(K, u, s.oo) == 1
        for f in (F, H, K):
            den = f.as_numer_denom()[1]
            # Ensure no spurious singularities at u=0 or u=r.
            for term in s.Poly(den, u).all_coeffs():
                positive(term.subs(r, r+3), r)

        rho = (Q(1, 3)+x*x)/(alpha*x)
        left = 2*(alpha-x)/theta + 2*(alpha-x)**3
        right = 3*alpha**3*M + alpha**2*H0/x + (target-x)*K
        num, den = s.cancel(left-right.subs(r, rho)).as_numer_denom()
        if den.subs({x: hi, u: 0}) < 0:
            num, den = -num, -den
        degrees = [rectangle(p, lo, hi) for p in (num, den)]
        assert degrees == [(15, 3), (12, 3)]
        print("PASS", lo, "<= x <=", hi, "degrees", degrees)


    # Check the rational threshold used in the matrix inequality.
    positive((theta*(2*u**3-Q(1, 9))-6*(u-Q(1, 3))**2).subs(u, u+Q(1, 2)), u)
    assert rows[0][0] == 0 and Q(rows[-1][1], 100) == target
    assert all(a[1] == b[0] for a, b in zip(rows, rows[1:]))
    for row in rows:
        verify(row)
    print("Certified uniform coefficient", target)


def check_tree_potential():
    """Section 3. Matrix expansion, terminal branches and scalar inequalities."""
    def sym(name):
        a, b, c, d, e, h = s.symbols(name+"0:6")
        return s.Matrix([[a, b, c], [b, d, e], [c, e, h]])

    def test(M):
        assert all(s.expand(t) == 0 for t in M)

    def potential(R, H, A):
        return s.trace((2*R**2-2*R*A-2*A*R)*H+2*A*R**2-Q(4, 3)*R**3)

    k = Q(12, 11)
    H, A, R, D = map(sym, ("h", "a", "r", "d"))
    z, v, r, p = s.symbols("z v r p")
    N = s.Matrix(s.symbols("n:3"))
    def sq(x):
        return s.expand(x.dot(x))
    grad = -2*((R-A)*(R-H)+(R-H)*(R-A))
    eq(potential(R+z*D, H, A).diff(z).subs(z, 0), s.trace(grad*D))
    eq(k*p*(potential(R, H/p, A+p*N*N.T/(2*k))-potential(R, H/p, A)),
       sq((H-p*R)*N)-sq(H*N))
    # Arbitrary symmetric perturbation of jointly diagonal data.
    W, T, G = [s.diag(*M.diagonal()) for M in (R, A, H)]
    Z, C = W-T, W-G
    eq(potential(W+D, G, T)-potential(W, G, T),
       -4*s.trace(Z*C*D)-2*s.trace((Z+C)*D**2)-Q(4, 3)*s.trace(D**3))
    a = 1/(2*k)
    b = 1-a
    d = 2*a*b
    e = 2*a*a*(1-a/3)
    def entry(w):
        A0 = 1+a*v
        return (2*w*w-4*w*A0)*v+2*A0*w*w-Q(4, 3)*w**3+v**2/k
    def mid(t):
        return Q(2, 3)-2*b*t-d*t**2-e*t**3
    def tail(t):
        return -2*b*t**2-t**3/4
    eq(entry(0), 2*a*v**2)
    eq(entry(1+a*v), mid(v))
    eq(entry(v), tail(v))
    eq(mid(v)-tail(v), Q(2, 3)*(1-b*v)**3)
    assert 0 < a < b and e/a <= d+2*a and 8*a*a*b < 1 and e <= 2*a*d
    assert s.discriminant(Q(2, 3)-2*b*v+2*b*b*v*v, v) < 0
    eq(2*mid(r)+mid(-2*r), 2-6*d*r**2+6*e*r**3)
    eq(2-2*tail(r)-8*a*r**2, (r-2)**2*(r+1)/2)
    eq(2-2*tail(2)-2*a*(-4)**2, 0)
    eq(2/(27*k), Q(11, 162))
    print("Matrix expansion, gradient and terminal estimate passed, c^2 =", Q(11, 162))


def main():
    check_matrix_threshold()
    check_centered_moment()
    print("Centered moment passed")
    check_two_readings()
    print("Two-reading bound passed", SCORE_LIMIT)
    check_polynomial()
    check_family()
    check_coating_blocks()
    check_endpoint_identities()
    check_tree_potential()
    check_three_transfers()
    check_slice_energy()
    check_slice_example()
    y, gap = check_slice_search()
    print("Slice optimizer rounded to", y, "and certified gap", gap.evalf(16))
    print("Polynomial, family and slice tests passed")


if __name__ == "__main__":
    main()

