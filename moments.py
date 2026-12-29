"""Exact moment reductions on grids, including collinear and repeated atoms."""

import math
import random
from fractions import Fraction as F
from itertools import product

D = 256
rng = random.Random(91324)


def col(point):
    x, y = point
    return (1, x, y, x * x, x * y, y * y)


def moment(pts, weights):
    return tuple(
        sum(p * z for p, z in zip(weights, row)) for row in zip(*map(col, pts))
    )


def relation(pts):
    # Eliminate using only rows, finding a right nullvector.
    mat = [[F(x) for x in row] for row in zip(*map(col, pts))]
    pivots = []
    for i in range(len(pts)):
        d = len(pivots)
        nz = next((r for r in range(d, 6) if mat[r][i]), None)
        if nz is None:
            result = [F(0)] * len(pts)
            result[i] = F(1)
            for j, k in enumerate(pivots):
                result[k] = -mat[j][i]
            assert moment(pts, result) == (0,) * 6
            return result
        pivots.append(i)
        mat[d], mat[nz] = mat[nz], mat[d]
        mat[d] = [x / mat[d][i] for x in mat[d]]
        for r in range(6):
            if r != d:
                mat[r] = [x - mat[r][i] * y for x, y in zip(mat[r], mat[d])]
    raise AssertionError("need at least seven points")


def validate(pts, weights, target):
    if len(pts) > 6 or min(weights) <= 0 or moment(pts, weights) != target:
        raise ValueError("invalid reduction")


def reduce_leaf(pts, weights):
    target = moment(pts, weights)
    while len(pts) > 6:
        z = relation(pts[:7])
        a = min(x / y for x, y in zip(weights, z) if y > 0)
        b = min(-x / y for x, y in zip(weights, z) if y < 0)
        left = [x - a * y for x, y in zip(weights, z)]
        right = [x + b * y for x, y in zip(weights, z)]
        p = b / (a + b)
        assert all(p * l + (1 - p) * r == x for l, r, x in zip(left, right, weights))
        branch = left if rng.randrange(p.denominator) < p.numerator else right
        pairs = [(t, w) for t, w in zip(pts, branch + weights[7:]) if w]
        pts, weights = map(list, zip(*pairs))
    validate(pts, weights, target)
    return list(zip(pts, weights))


def partition(items, n):
    j0 = int(math.log2(n) / 2)

    def visit(items, j):
        side = F(1, 2**j)
        mass = sum(w for t, w in items)
        if (mass * side * (1 + abs(j - j0)) ** 2) ** 2 * n**3 <= 1:
            yield j, items
            return
        cells = {}
        for t, w in items:
            key = tuple(x * (2 ** (j + 1)) // D for x in t)
            cells.setdefault(key, []).append((t, w))
        for cell in cells.values():
            yield from visit(cell, j + 1)

    return list(visit(items, 0))


def kernel(t, x, y):
    angle = 2 * math.pi * t[0] / D
    T = (1 + t[1] / D) / 4
    u = x * math.cos(angle) + y * math.sin(angle)
    return max(0, T + u) ** 1.5 - T**1.5 - 1.5 * math.sqrt(T) * u


def trial(pts, n, label):
    old = [(t, F(1, len(pts))) for t in pts]
    leaves = partition(old, n)
    new = [a for j, items in leaves for a in reduce_leaf(*map(list, zip(*items)))]
    assert moment(*zip(*old)) == moment(*zip(*new))
    err = 0
    for i, j in product(range(-4, 5), repeat=2):
        a, b = [
            math.fsum(float(w) * kernel(t, i / 4, j / 4) for t, w in rule)
            for rule in (old, new)
        ]
        err = max(err, abs(a - b))
    print(
        label,
        n,
        len(old),
        len(leaves),
        max(i for i, v in leaves),
        len(new),
        f"{err:.3e}",
    )


if __name__ == "__main__":
    print("case N input occupied-leaves max-depth output grid-error")
    for n in (4, 16, 64):
        trial(list(product(range(0, D, 8), repeat=2)), n, "square")
        trial([(i, i) for i in range(D)], n, "line")
        trial(
            [(1, 1)] * 100 + [(i, j) for i in [0, 1, 254, 255] for j in range(64)],
            n,
            "cluster",
        )
    pts = [(0, 0), (1, 1), (2, 2)]
    target = moment(pts, [F(1, 3)] * 3)
    for weights in [[F(1, 4), F(1, 2), F(1, 4)], [F(-1), F(3), F(-1)]]:
        try:
            validate(pts, weights, target)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("Rejected an altered second moment and negative weights")
