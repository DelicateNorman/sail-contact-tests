"""Symbolic checks and an exact three-beam example. Run without -O."""

from itertools import product

import sympy as s

Q = s.Rational


def require_zero(z):
    if s.simplify(z) != 0:
        raise ValueError(z)


def remainder_checks(alpha):
    u, v = s.symbols("u v", real=True)
    a, b = u + v, u - v
    norm = s.sqrt((a * a + b * b) / 2)
    L = norm**3 - (a**3 + b**3) / 2 + alpha * (a - b) * (a * a - b * b)
    require_zero(s.diff(L, v, 2).subs({u: 1, v: 0}))
    # Parameterize the unit circle by a slope, avoiding sqrt simplification.
    t = s.symbols("t", positive=True)
    x, y = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    H = s.hessian(L, (u, v)) / 3
    H = H.applyfunc(
        lambda p: s.factor(p.subs({u: x, v: y})).replace(
            lambda z: z.is_Pow and z.exp == Q(1, 2), lambda z: s.sqrt(s.factor(z.base))
        )
    )
    require_zero(H.trace() - 3 * (1 - x))
    require_zero(H.det() - (1 - x) ** 3)
    require_zero(H[0, 1] - y * (x - 1))
    # Exact lower certificate for integral of fourth power via second moment.
    c = s.symbols("c", real=True)
    require_zero(
        s.integrate((1 - t) * (1 + t * c) ** 2, (t, 0, 1))
        - ((c + 2) ** 2 / 12 + Q(1, 6))
    )
    # Cauchy gives the weighted fourth moment >= 1/18.
    for power, coeff in [(2, -alpha), (4, -Q(3, 512))]:
        p = (1 - t**2 / 4) ** Q(3, 4)
        require_zero(s.diff(p, t, power).subs(t, 0) / s.factorial(power) - coeff)


def scalar_tests():
    # Choose integer roots and include exact zero. When signs cross,
    # use the universal upper allowance 4 |U1-U2|^{3/2}.
    values = [i * abs(i) for i in range(-8, 9)]
    for x, y in product(values, repeat=2):
        a, b = s.sqrt(max(0, x)), s.sqrt(max(0, y))
        err = (Q(1, 2) * (a * a + b * b)) ** Q(3, 2)
        err += Q(3, 16) * (a - b) * (a * a - b * b - x + y)
        err -= (Q(1, 2) * max(0, x + y)) ** Q(3, 2)
        if x * y >= 0:
            require_zero(err)
        else:
            assert err <= 4 * s.Integer(abs(x - y)) ** Q(3, 2)
    print(len(values) ** 2, "signed pairs including both grazing endpoints")


def example(diagonal):
    # Start in the unscaled y-plane. The one-axis profile is
    # -3 y^2/4 + f_{1/64}(y)/2. Solve it separately for either sign.
    y, a = s.symbols("y a", real=True)
    depth = Q(1, 64)
    left = -3 * y * y / 4 - depth ** Q(3, 2) / 2 - Q(3, 4) * s.sqrt(depth) * y
    (neg,) = s.solve(s.diff(left, y), y)
    assert neg < -depth
    right = (left + a**3 / 2).subs(y, a * a - depth)
    roots = s.solve(s.diff(right, a), a)
    crit = [neg] + sorted(r * r - depth for r in roots if r > 0)
    assert crit == [-Q(1, 16), 0, Q(1, 8)]
    k = (4 * left.subs(y, neg)) ** Q(1, 4)
    require_zero(128 * k**4 - 1)
    require_zero(right.subs(a, s.sqrt(crit[2] + depth)) - k**4 / 4)
    assert len(list(product(crit, repeat=2))) == 9
    pts, weights = [], []
    for j in range(2):
        for d, p in [(crit[0], Q(1, 3)), (crit[2], Q(1, 6))]:
            pts.append(s.eye(2)[:, j] * d / k**2)
            weights.append(p)
    X = s.Matrix.hstack(*pts)
    W = s.diag(*weights)
    assert X * s.Matrix(weights) == s.zeros(2, 1)
    assert X * W * X.T == s.eye(2) / 2
    for i in range(2):
        T = depth / k**2
        heights = [x + T for x in X[i, :]]
        z = s.Matrix([s.sqrt(max(0, h)) for h in heights])
        require_zero(z.dot(weights) - s.sqrt(T))
        require_zero(z.applyfunc(lambda t: t**3).dot(weights) - T ** Q(3, 2) - k)
        for d in X * W * z - k * s.eye(2)[:, i]:
            require_zero(d)
    h = (s.ones(1, 2) * X) / s.sqrt(2)
    test = s.Matrix([max(0, d) ** Q(3, 2) for d in h]).dot(weights)
    require_zero(test - diagonal)
    assert test > k


if __name__ == "__main__":
    remainder_checks(Q(3, 16))
    print("Remainder curvature, Taylor coefficients and weighted bound OK")
    scalar_tests()
    example(Q(1, 3))
    print("9 critical points, 4 level contacts, unused test = 1/3")
    for f, z in [(remainder_checks, Q(3, 8)), (example, Q(1, 4))]:
        try:
            f(z)
        except ValueError:
            continue
        raise AssertionError("mutation accepted")
    print("Rejected wrong curvature coefficient and wrong diagonal value")
