#!/usr/bin/env python3
"""Exact finite tests accompanying the paper on graphs of locally indicable groups.

These calculations exercise the identities on finite data. The theorems
about all groups and the infinite-dimensional steps require the proof.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from random import Random


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def plus(a, b, sign=1):
    return [[x + sign * y for x, y in zip(row, other)]
            for row, other in zip(a, b)]


def mul(a, b):
    c = zeros(len(a), len(b[0]))
    for i, row in enumerate(a):
        for k, x in enumerate(row):
            if x:
                for j, y in enumerate(b[k]):
                    if y:
                        c[i][j] += x * y
    return c


def block(a, b, c, d):
    return [x + y for x, y in zip(a, b)] + [x + y for x, y in zip(c, d)]


def reduction(mat):
    a = [[Q(x) for x in row] for row in mat]
    pivots = []
    for j in range(len(a[0])):
        r = len(pivots)
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        scale = a[r][j]
        a[r] = [x / scale for x in a[r]]
        for i, row in enumerate(a):
            if i != r and row[j]:
                a[i] = [x - row[j] * y for x, y in zip(row, a[r])]
        pivots.append(j)
    return a, pivots


def rank(a):
    return len(reduction(a)[1])


def kernel(a):
    mat, pivots = reduction(a)
    free = [j for j in range(len(mat[0])) if j not in pivots]
    result = zeros(len(mat[0]), len(free))
    for col, j in enumerate(free):
        result[j][col] = 1
        for i, k in enumerate(pivots):
            result[k][col] = -mat[i][j]
    check(not any(map(any, mul(a, result))), "kernel basis")
    return result


# Rounding in the diagonal copy of the plane on five atoms. A line other
# than one in this list has no larger intersection score than a listed line.
BOT, TOP = 0, 1
SPACES = (BOT, TOP, (1, 0), (0, 1), (1, 1), (1, -1))


def dim(s):
    return 0 if s == BOT else 2 if s == TOP else 1


def meet_dim(x, y):
    return dim(y) if x == TOP else dim(x) if y == TOP or x == y else 0


def image_rank(s, row):
    return int(s == TOP or (s != BOT and sum(x * y for x, y in zip(s, row)) != 0))


def rounding():
    count = ties = strict = 0
    for atoms in combinations_with_replacement(SPACES, 5):
        count += 1
        intercept = {v: Q(sum(meet_dim(s, v) for s in atoms), len(atoms))
                     for v in SPACES}
        breaks = {Q(0), Q(1)}
        for x, y in combinations(SPACES, 2):
            if dim(x) != dim(y):
                p = (intercept[x] - intercept[y]) / (dim(x) - dim(y))
                if 0 < p < 1:
                    breaks.add(p)

        def choose(t):
            f = {v: intercept[v] - t * dim(v) for v in SPACES}
            best = [v for v in SPACES if f[v] == max(f.values())]
            winner = max(best, key=dim)
            check(all(meet_dim(v, winner) == dim(v) for v in best), "greatest")
            return winner, len(best)

        total = 0
        costs = [0] * 4
        grid = sorted(breaks)
        for a, b in zip(grid, grid[1:]):
            t = (a + b) / 2
            v = choose(t)[0]
            if b < 1:
                right, size = choose(b)
                check(v == right, "left derivative at a tie")
                ties += int(size > 1)
            if b == 1:
                check(intercept[v] == dim(v), "final segment")
            total += (b - a) * dim(v)
            for i, row in enumerate(SPACES[2:]):
                true = Q(sum(image_rank(s, row) for s in atoms), 5)
                check(not image_rank(v, row) or t <= true, "comparison")
                costs[i] += (b - a) * image_rank(v, row)
        check(total == intercept[TOP], "dimension integral")
        for row, cost in zip(SPACES[2:], costs):
            true = Q(sum(image_rank(s, row) for s in atoms), 5)
            check(cost <= true, "rank integral")
            strict += int(cost < true)
    check(ties and strict, "rounding controls")
    print(f"Rounding: {count} multisets, {ties} ties, {strict} strict rank savings")


# Ordinals in Cantor normal form represented by descending tuples
# (exponent, multiplicity). Python's tuple ordering gives their order.
ZERO = ()
ONE = ((ZERO, 1),)


def canon(c):
    return tuple(sorted(((x, n) for x, n in c.items() if n), reverse=True))


def add_weight(a, b):
    out = Counter(dict(a))
    out.update(dict(b))
    return canon(out)


def multiply_weight(a, b):
    out = Counter()
    for x, n in a:
        for y, m in b:
            out[add_weight(x, y)] += n * m
    return canon(out)


def inverse_weight(a):
    return ((((a, 1),), 1),)


def sum_weights(items):
    acc = ZERO
    for entry in items:
        acc = add_weight(acc, entry)
    return acc


def weights():
    one_inv = inverse_weight(ONE)
    samples = [ONE, add_weight(ONE, ONE), one_inv,
               add_weight(ONE, one_inv), inverse_weight(one_inv)]
    tests = 0
    arrays = [{0: a} for a in samples]
    arrays += [{-1: a, 1: b} for a in samples for b in samples]
    arrays += [{-2: a, 0: b, 1: c} for a, b, c in product(samples[:3], repeat=3)]
    for left, right in product(arrays, repeat=2):
        cap = multiply_weight(sum_weights(left.values()), sum_weights(right.values()))
        output = {}
        for i, a in left.items():
            for j, b in right.items():
                output[i + j] = add_weight(output.get(i + j, ZERO),
                                           multiply_weight(a, b))
        check(sum_weights(output.values()) == cap, "distributivity")
        if len(left) + len(right) > 2:
            check(all(x < cap for x in output.values()), "single-degree matching")
        tests += 1
    inv_steps = 0
    for a, b in product(samples, repeat=2):
        beta = add_weight(a, b)
        cap, lead = inverse_weight(beta), inverse_weight(a)
        term = lead
        total = ZERO
        for _ in range(14):
            total = add_weight(total, term)
            check(total < cap and beta < cap, "inverse coefficient budget")
            term = multiply_weight(term, multiply_weight(b, lead))
            inv_steps += 1
    print(f"Weights: {tests} products of degree lists, {inv_steps} inverse partial sums")


# Skew polynomials over 3 by 3 matrices. The order-three automorphism is
# conjugation by a cyclic permutation. Right coefficients matter here.
I3 = eye(3)
Z3 = zeros(3, 3)


def twist(a, k):
    return [[a[(i - k) % 3][(j - k) % 3] for j in range(3)] for i in range(3)]


def poly_mul(p, q):
    out = {}
    for i, a in p.items():
        for j, b in q.items():
            out[i + j] = plus(out.get(i + j, Z3), mul(twist(a, -j), b))
    return {k: v for k, v in out.items() if any(map(any, v))}


def window(p, n):
    ans = zeros(3 * n, 3 * n)
    for j in range(n):
        for k, a in p.items():
            i = j + k
            if 0 <= i < n:
                v = twist(a, -j)
                for r in range(3):
                    ans[3 * i + r][3 * j:3 * j + 3] = v[r]
    return ans


def depth(p):
    return max(0, -min(p, default=0))


def skew_windows():
    rng = Random(718)
    tests = nonzero = sharp = 0
    for trial in range(54):
        def poly():
            return {i: [[rng.randint(-2, 2) for _ in range(3)] for _ in range(3)]
                    for i in range(rng.randint(-3, 0), rng.randint(1, 3) + 1)}
        f, g, h = poly(), poly(), poly()
        if trial == 0:
            f, g = {-2: I3}, {2: I3}
        fg = poly_mul(f, g)
        check(poly_mul(fg, h) == poly_mul(f, poly_mul(g, h)), "skew product")
        for n in (1, 3, 6, 9):
            delta = plus(window(fg, n), mul(window(f, n), window(g, n)), -1)
            loss = rank(delta)
            bound = 3 * (depth(f) + depth(g))
            check(loss <= bound, "two boundary estimate")
            check(all(not any(row[3 * depth(g):])
                      for row in delta[:3 * max(0, n - depth(f))]), "boundary location")
            nonzero += int(loss > 0)
            sharp += int(loss == bound > 0)
            tests += 1
    check(sharp > 0 and nonzero > 0, "nonzero boundary controls")
    print(f"Skew windows: {tests} products, {nonzero} boundary losses, {sharp} sharp")

    # B = I - H and B inverse. H starts in degree one. The untruncated
    # polynomial S has rank six over the central rational function field
    # after untwisting by a cyclic matrix. Its two off-diagonals are
    # invertible monomials. No finite inversion of a singular window is used.
    h = {1: [[1, 2, 0], [0, 1, 0], [1, 0, 1]],
         3: [[0, 1, 0], [0, 0, 1], [1, 1, 0]]}
    b = {0: I3}
    b.update({k: plus(Z3, v, -1) for k, v in h.items()})
    inv = {0: I3}
    for k in range(1, 29):
        c = Z3
        for i, m in h.items():
            if k >= i:
                c = plus(c, mul(twist(m, -(k - i)), inv[k - i]))
        inv[k] = c
    for p in (poly_mul(b, inv), poly_mul(inv, b)):
        check({k: v for k, v in p.items() if k <= 28} == {0: I3}, "formal inverse")
    schur = strict = 0
    neg = lambda a: [[-x for x in row] for row in a]
    for s, u, v in ((2, 0, 0), (-3, 1, 0), (1, -2, 2), (0, -3, -1), (-1, 0, 3)):
        a = poly_mul({s: I3}, b)
        ai = poly_mul(inv, {-s: I3})
        U, V = {u: I3}, {v: I3}
        ua = poly_mul(U, ai)
        av = poly_mul(ai, V)
        expr = poly_mul(ua, V)
        j = u + v - s
        check(min(expr) == j and rank(expr[j]) == 3, "leading monomial")
        lo = min(0, u, v, s)
        hi = max(0, u, v, s + 3)
        for n in (2, 5, 8, 11):
            a0, u0, v0 = window(a, n), window(U, n), window(V, n)
            z = zeros(3 * n, 3 * n)
            ident = eye(3 * n)
            mat = block(z, u0, neg(v0), a0)
            p = block(ident, neg(window(ua, n)), z, ident)
            q = block(ident, z, window(av, n), ident)
            f0 = window(expr, n)
            diff = plus(mul(mul(p, mat), q), block(f0, z, z, a0), -1)
            # PS has blocks [F,0] and [-V,A].
            cost = depth(ua) - lo + max(depth(expr), depth(V), depth(a)) + depth(av)
            check(rank(diff) <= 6 * cost, "Schur product errors")
            check(abs(rank(mat) - 6 * n) <= 6 * (hi - lo), "polynomial bound")
            check(rank(a0) >= 3 * (n - depth(a) - depth(ai)), "auxiliary inverse")
            rf = rank(f0)
            lower = 3 * max(0, n - abs(j))
            check(rf >= lower, "triangular lower bound")
            strict += int(rf > lower)
            C = 6 * (hi - lo + cost + depth(a) + depth(ai))
            check(abs(3 * n - rf) <= C, "full finite estimate")
            schur += 1
    check(strict == 3, "negative shifts can have strict lower bounds")
    print(f"Schur tests: {schur} reductions, {strict} strict leading bounds, inverse through degree 28")


# Hamilton quaternions with integer coordinates inside the rational
# quaternion division ring. Our smaller coefficient field is Q(i).
Q0 = (0, 0, 0, 0)
Q1 = (1, 0, 0, 0)


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def qtwist(x, n):
    a, b, c, d = x
    return x if n % 2 == 0 else (a, -b, c, -d)  # conjugation by j


def qseries(x, y):
    r = {}
    for i, a in x.items():
        for j, b in y.items():
            c = qmul(qtwist(a, -j), b)
            r[i + j] = tuple(u + v for u, v in zip(r.get(i + j, Q0), c))
    return {k: c for k, c in r.items() if c != Q0}


def denominator_descent():
    # X = (1 - z^m p)^(-1), computed recursively. Multiply a right
    # denominator by a polynomial in all m residues, then descend the denominator.
    cases = rows = failures_wrong_side = 0
    p = (1, 2, 0, 0)
    pr = lambda x: (x[2], x[3], 0, 0)
    wrong = lambda x: (x[2], -x[3], 0, 0)
    for m in (1, 2, 3, 4, 5):
        base = {0: Q1, m: tuple(-a for a in p)}
        x = {0: Q1}
        for k in range(1, 51):
            x[m*k] = qmul(qtwist(x[m*(k-1)], -m), p)
        for test in (qseries(base, x), qseries(x, base)):
            check({i: a for i, a in test.items() if i <= m*50} == {0: Q1},
                  "quaternion series inverse")
        d = {k: (3-k, k*k-1, k+4*m, 2*k+1) for k in range(-2*m, 3*m)}
        r = qseries(base, d)
        for residue in range(m):
            def compress(poly):
                comp = {i: a for i, a in poly.items() if i % m == residue}
                return {i // m: a for i, a in qseries(comp, {-residue: Q1}).items()}
            den = compress(r)
            num = compress(d)
            descended = {j: pr(c) for j, c in den.items()}
            check(any(c != Q0 for c in descended.values()), "nonzero denominator")
            for k in range(-2, 48):
                def row(mapping):
                    total = Q0
                    for j, v in den.items():
                        w = qtwist(x.get(m*(k-j), Q0), -m*j)
                        add = qmul(w, mapping(v))
                        total = tuple(a + b for a, b in zip(total, add))
                    return total
                check(row(lambda v: v) == num.get(k, Q0), "original row")
                check(row(pr) == pr(num.get(k, Q0)), "left-linear extraction")
                if k > 2 and row(wrong) != Q0:
                    failures_wrong_side += 1
                rows += 1
            cases += 1
    check(failures_wrong_side > 0, "right-linear extraction must fail somewhere")
    print(f"Denominator descent: {cases} residue components, {rows} rows,"
          f" {failures_wrong_side} failed tail rows with wrong handedness")


# D = Hamilton quaternions over Q(sqrt(2)), E = Hamilton quaternions over Q.
# Use integral coefficients, E is noncommutative and is not central in D.
O = (0,)*8
Q8_ONE, I, J, K = (tuple(int(i == j) for i in range(8)) for j in range(4))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def times(x, y):
    out = [0]*8
    for a, r in enumerate(x):
        if r:
            for b, s in enumerate(y):
                if s:
                    i, j = a % 4, b % 4
                    sign = -1 if i and j and (j-i) % 3 != 1 else 1
                    out[a ^ b] += sign * r * s * (2 if a >= 4 and b >= 4 else 1)
    return tuple(out)


def sigma(x, k):
    # i->j->k->i and sqrt(2)->-sqrt(2).
    for _ in range(k % 6):
        a, b, c, d, e, f, g, h = x
        x = (a, d, b, c, -e, -h, -f, -g)
    return x


def pluspoly(a, b):
    out = dict(a)
    for j, v in b.items():
        out[j] = add(out.get(j, O), v)
    return {j: v for j, v in out.items() if v != O}


def left_product(a, b):
    # Left coefficients in z, deliberately opposite to the paper's right coefficients.
    out = {}
    for j, x in a.items():
        for k, y in b.items():
            out[j+k] = add(out.get(j+k, O), times(x, sigma(y, j)))
    return {j: v for j, v in out.items() if v != O}


def order_six_descent():
    check(times(I, J) == K and times(J, I) == neg(K), "Hamilton orientation")
    rng = Random(76245)

    def extract(x, wrong=False):
        a, b = x[:4]+(0,)*4, x[4:]+(0,)*4
        if wrong:
            return add(times(J, a), times(I, b))
        return add(times(a, J), times(b, I))

    rows = tails = wrong_side = wrong_power = denominators = 0
    for m in (1, 2, 3, 4, 5, 7, 8):
        # u = z^m i. Construct positive and negative powers independently.
        u, back = {m: sigma(I, m)}, {-m: neg(I)}
        check(left_product(u, back) == left_product(back, u) == {0: Q8_ONE}, "u inverse")
        powers = {0: {0: Q8_ONE}}
        for n in range(1, 34):
            powers[n] = left_product(powers[n-1], u)
            powers[-n] = left_product(powers[1-n], back)

        def tau(x, k):
            for _ in range(k % 6):
                x = sigma(times(times(I, x), neg(I)), m)
            return x

        def from_u(terms):
            out = {}
            for j, x in terms.items():
                out.update(left_product(powers[j], {0: x}))
            return out

        def to_u(poly, residue):
            # Component times z^(-residue) on the right. Multiply a monomial
            # on the left by u^(-j) to read its *right* coefficient.
            out = {}
            for k, v in poly.items():
                j, r = divmod(k, m)
                if r == residue:
                    out[j] = left_product(powers[-j], {m*j: v})[0]
            return out

        h = from_u({1: add(Q8_ONE, I), 2: add(J, K)})
        p = from_u({-1: add(Q8_ONE, K), 0: neg(J), 2: I})
        b = {0: Q8_ONE}
        b.update({j: neg(v) for j, v in h.items()})
        f = {i: tuple(rng.randint(-3, 3) for _ in range(8)) for i in range(-2*m, 3*m)}
        r, s = left_product(b, f), left_product(p, f)
        # X = p*(1-h)^(-1). Compute powers in the z convention, truncating
        # only positive h-powers. No instances of the coefficient recursion.
        value, term = {}, {0: Q8_ONE}
        for _ in range(30):
            value = pluspoly(value, left_product(p, term))
            term = {j: v for j, v in left_product(h, term).items() if j <= 29*m}
        check(all(j % m == 0 and x[4:] == (0,)*4 for j, x in value.items()), "support")
        coeff = to_u(value, 0)
        check(from_u(coeff) == value, "change of uniformizer")
        for residue in range(m):
            den, num = to_u(r, residue), to_u(s, residue)
            check(any(extract(x) != O for x in den.values()), "denominator survival")
            denominators += 1
            for k in range(-3, 27):
                # The largest requested coefficient is number 28, exact
                # because the first omitted power in the inverse starts at 30.
                raw = good = bad = opposite = O
                for j, x in den.items():
                    w = coeff.get(k-j, O)
                    factor = tau(w, -j)
                    raw = add(raw, times(factor, x))
                    good = add(good, times(factor, extract(x)))
                    bad = add(bad, times(factor, extract(x, True)))
                    opposite = add(opposite, times(tau(w, j), extract(x)))
                check(raw == num.get(k, O), "right coefficient recurrence")
                check(good == extract(raw), "left-linear extraction")
                rows += 1
                if k > 4:
                    check(raw == good == O, "descended tail")
                    tails += 1
                    wrong_side += int(bad != O)
                    wrong_power += int(opposite != O)
    check(tails == 660 and wrong_power == 594 and wrong_side > 0,
          "handedness and twist-sign controls")
    print("Noncommutative descent:", denominators, "components,", rows, "rows,",
          tails, "zero tail rows")
    print("  negative controls:", wrong_side, "wrong linearity failures,",
          wrong_power, "wrong twist-sign failures")


def support_symmetry():
    # (b,n) acts by t -> b + 2^n t. The stabilizer of zero is the
    # dilation subgroup, which is not normal. A sparse Z-valued lamp
    # configuration is indexed by dyadic cosets and a positive integer.
    one = (Q(0), 0)
    x = (Q(0), 1)
    y = (Q(1), 0)

    def times(g, h):
        return (g[0] + pow(Q(2), g[1]) * h[0], g[1] + h[1])

    def inverse(g):
        return (-g[0] * pow(Q(2), -g[1]), -g[1])

    def lamp_product(g, h):
        a, b = g
        c, d = h
        moved = {(b[0] + pow(Q(2), b[1]) * t, k): v for (t, k), v in c.items()}
        lamps = Counter(a)
        lamps.update(moved)
        return ({k: v for k, v in lamps.items() if v}, times(b, d))

    check(times(times(x, y), inverse(x)) == times(y, y), "dyadic relation")
    check(times(times(y, x), inverse(y))[0] != 0, "nonnormality control")
    lamp = ({(Q(0), 1): 1}, one)
    minus = ({(Q(0), 1): -1}, one)
    nonfixed = tests = 0
    for i, n in product(range(-8, 9), range(-5, 6)):
        b = (Q(i, 8), n)
        check(times(b, inverse(b)) == one, "affine inverse")
        a, c = lamp_product(lamp_product(lamp, ({}, b)), minus)
        check(c == b and (not a) == (i == 0), "coset stabilizer")
        if a:
            copies = {tuple(sorted((t, k, v) for (t, _), v in a.items()))
                      for k in range(1, 25)}
            check(len(copies) == 24, "distinct copy orbit")
            nonfixed += 1
        tests += 1
    print(f"Support: {tests} dyadic elements, {nonfixed} moved, 24 copies per moved element")


def tree_cost(rows, private, edges, edge_cols, spaces):
    total = sum(len(cols) - rank(q) for cols, q in zip(edge_cols, spaces))
    for v, local in enumerate(rows):
        out = [[row[j] for j in private[v]] for row in local]
        for e, (a, b) in enumerate(edges):
            if v in (a, b):
                val = mul([[row[j] for j in edge_cols[e]] for row in local], spaces[e])
                out = [r + w for r, w in zip(out, val)]
        total += rank(out)
    return total


def trees():
    rng = Random(833)
    trials = masks = mixed = 0
    for width in (1, 2, 3):
        for n in range(2, 9):
            for repeat in range(6):
                edges = [(rng.randrange(i), i) for i in range(1, n)]
                private = [[v] for v in range(n)]
                edge_cols = [list(range(n + width*i, n + width*(i+1)))
                             for i in range(n - 1)]
                nc = n + (n - 1) * width
                rows = []
                for v in range(n):
                    indices = private[v] + [j for e, ends in enumerate(edges)
                                            if v in ends for j in edge_cols[e]]
                    local = zeros(1 + rng.randrange(width + 1), nc)
                    for row in local:
                        for j in indices:
                            row[j] = rng.choice((-2, -1, 0, 0, 1, 2))
                        if (v + repeat) % 3 == 0:
                            row[v] = 0
                    rows.append(local)
                mat = [r for local in rows for r in local]
                k = kernel(mat)
                spaces = [[k[j] for j in cols] for cols in edge_cols]
                direct = rank(mat)
                cost = tree_cost(rows, private, edges, edge_cols, spaces)
                check(cost == direct, "tree minimum")
                mixed += sum(0 < rank(p) < width for p in spaces)
                if width == 1:
                    costs = []
                    for bits in product((0, 1), repeat=n - 1):
                        q = [[[bit]] for bit in bits]
                        costs.append(tree_cost(rows, private, edges, edge_cols, q))
                    check(min(costs) == direct, "all scalar masks")
                    masks += len(costs)
                trials += 1

    # A kernel diagonal in a width-two edge. Coordinate subsets miss it.
    rows = [[[1, -1]], [[1, -1]]]
    args = rows, [[], []], [(0, 1)], [[0, 1]]
    full = tree_cost(*args, [kernel(rows[0] + rows[1])])
    coordinate = min(tree_cost(*args, [[[x, 0], [0, y]]])
                     for x, y in product((0, 1), repeat=2))
    check((full, coordinate) == (1, 2), "correlated edge control")
    # Removing a cycle edge does not separate its endpoints.
    cycle = [[-1, 0, 1], [1, -1, 0], [0, 1, -1]]
    args = [[r] for r in cycle], [[], [], []], [(0, 1), (1, 2), (2, 0)], [[0], [1], [2]]
    local = min(tree_cost(*args, [[[b]] for b in bits])
                for bits in product((0, 1), repeat=3))
    check((rank(cycle), local) == (2, 3), "cycle control")
    check(mixed > 0, "intermediate edge dimensions")
    print(f"Trees: {trials} systems, {masks} scalar masks, {mixed} intermediate edge spaces")
    print("Controls: correlated cost 1 versus coordinate cost 2, cycle rank 2 versus local cost 3")


def crossing_reductions():
    # One loop with independent occurrences of its edge coordinate.
    # Work in a permutation representation with noncommuting vertex
    # and crossing matrices. Only block elimination is used here.
    shift = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]
    back = mul(shift, shift)
    flip = [[0, 1, 0], [1, 0, 0], [0, 0, 1]]
    check(mul(shift, flip) != mul(flip, shift), "noncommuting control")
    avg = [[Q(x, 2) for x in row] for row in plus(I3, flip)]
    check(mul(avg, avg) == avg, "private projection")
    rng = Random(4311)
    cases = forward = backward = killed = 0
    for trial in range(14):
        terms = []
        for i in range(3):
            steps = [(rng.choice([I3, flip]), rng.choice((-1, 1)))
                     for _ in range((trial + i) % 4)]
            terms.append((rng.choice((-1, 1)), steps, rng.choice([I3, flip])))
        if trial == 0:
            terms = [(1, terms[2][1], flip), (-1, terms[2][1], flip)]
        b = sum(len(s) for _, s, _ in terms)
        for q in (I3, avg, Z3):
            big = zeros(3*(b + 1), 3*(b + 1))
            direct = Z3

            def put(i, j, m, sign):
                for k, row in enumerate(m):
                    for l, val in enumerate(row):
                        big[3*i + k][3*j + l] += sign * val

            index = 0
            for sign, steps, end in terms:
                src, transport, actual = 0, q, q
                for vertex, direction in steps:
                    index += 1
                    put(index, src, mul(vertex, transport), -1)
                    if direction > 0:
                        put(index, index, I3, 1)
                        transport = shift
                        forward += 1
                    else:
                        put(index, index, shift, 1)
                        transport = I3
                        backward += 1
                    src = index
                    actual = mul(shift if direction > 0 else back, mul(vertex, actual))
                put(0, src, mul(end, transport), sign)
                direct = plus(direct, mul(end, actual), sign)
            check(rank(big) == 3*b + rank(direct), "forward and reverse")
            killed += int(rank(direct) == 0)
            cases += 1
    check(0 < killed < cases and forward and backward, "crossing controls")
    print(f"Crossing reductions: {cases} systems, {forward} forward, {backward} reverse,"
          f" {killed} zero reduced matrices")


# Additional numerical check. After enough repetitions a nonzero fractional
# part can be brought into the middle third of the unit interval.
def amplification():
    count = slack = 0
    for denominator in range(2, 101):
        for numerator in range(1, denominator):
            lam = Q(numerator, denominator)
            alpha = min(lam, 1 - lam)
            n = -(-alpha.denominator // (3 * alpha.numerator))
            amplified = (n * lam) % 1
            check(Q(1, 3) <= amplified <= Q(2, 3), "block frequency")
            check(amplified * (1 - amplified) >= Q(2, 9), "threshold")
            # Translation of the rank by its integer part sets k = 0.
            for integer in range(-3, 5):
                rhs = (lam * (1 - integer) + (1 - lam) * max(-integer, 0)
                       + lam * max(integer - 1, 0))
                check(max(lam - integer, 0) == rhs, "integer slack identity")
                slack += 1
            count += 1
    print(f"Amplification: {count} fractions with multiplicity, {slack} slack identities")


def main():
    rounding()
    weights()
    skew_windows()
    denominator_descent()
    order_six_descent()
    support_symmetry()
    trees()
    crossing_reductions()
    amplification()
    print("PASS: exact finite checks only")


if __name__ == "__main__":
    main()
