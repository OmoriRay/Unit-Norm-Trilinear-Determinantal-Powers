"""v2.0.0 (2026-12-30). Exact finite certificates over the integers and rationals."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product

totals = Counter()


def verify(condition):
    assert condition
    totals['checks'] += 1


def reject(mutated_condition):
    assert not mutated_condition, "mutation escaped detection"
    totals['mutations'] += 1


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def scale(c, a):
    return tuple(tuple(c * x for x in row) for row in a)


def add(*ms):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*ms))


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols)
                 for row in a)


def kron(a, b):
    return tuple(tuple(x*y for x in r for y in s) for r in a for s in b)


def scalar_part(a, c):
    return all(a[i][j] + a[j][i] == 2*c*(i == j)
               for i, j in product(range(len(a)), repeat=2))


def bundle(ms):
    return all(scalar_part(mul(transpose(x), y), int(i == j))
               for i, x in enumerate(ms) for j, y in enumerate(ms))


def rho(n):
    a, b = divmod((n & -n).bit_length() - 1, 4)
    return 8*a + 2**b


I = eye(2)
J = ((0, 1), (-1, 0))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
A = kron(Z, scale(-1, J))
B = kron(J, I)
QUAT = (eye(4), A, B, mul(A, B))


def volume(i, j, k):
    return (j-i)*(k-i)*(k-j)//2


def matrices():
    # Recover the real table from the antilinear intertwiner, including
    # h=0 and the odd-generator eigenspace exchange.
    divisors = []
    for k in range(33):
        h, odd = divmod(k, 2)
        sign = (-1)**(h*(h-1)//2 + h % 2)
        double = sign < 0 or (odd and h % 2 == 0)
        size = 2**h * (2 if double else 1)
        verify(size == 16**(k//8) * (1, 2, 4, 4, 8, 8, 8, 8)[k % 8])
        divisors.append(size)
    for v, u in product(range(16), (1, 3, 5)):
        n = 2**v * u
        verify(rho(n) == sum(n % d == 0 for d in divisors))
    reject(divisors[1] == 1)
    reject(divisors[2] == 2)

    # Both orientations of the realified complex size-two model.
    for eta in (-1, 1):
        qs = (*QUAT[:3], scale(-eta, QUAT[3]))
        verify(bundle(qs))
        reject(bundle((*qs, A)))
        mixed = {}
        for i, j, k in product(range(4), repeat=3):
            idx = [t for t in (i, j, k) if t]
            c = [1, 0, -int(len(set(idx)) == 1), eta*volume(i, j, k)][len(idx)]
            m = mul(mul(qs[i], qs[j]), qs[k])
            verify(scalar_part(m, c))
            reject(scalar_part(m, c+1))
            if len(idx) == 3:
                mixed[i, j, k] = c
        mixed[1, 2, 3] *= -1
        reject(any(all(c == s*volume(*key) for key, c in mixed.items())
                   for s in (-1, 1)))
    seven = [kron(kron(a, b), c) for a, b, c in [
        (J, J, J), (I, Z, J), (I, X, J), (Z, J, I),
        (X, J, I), (J, I, Z), (J, I, X)]]
    verify(bundle([eye(8)] + seven))
    verify(bundle([eye(16), kron(J, eye(8))] + [kron(Z, g) for g in seven]))

    # Realify the actual X,Y blocks with the complex coordinate last.
    p = kron(kron(Z, eye(4)), scale(-1, J))
    first = [eye(16), kron(J, eye(8))]
    def side(left):
        def embed(g):
            return kron(g, I) if left else kron(I, g)
        return [eye(16), kron(J, kron(embed(X), I)), kron(J, kron(embed(J), J))]
    second = side(True)
    third = [mul(g, p) for g in side(False)]
    verify(all(map(bundle, (first, second, third))))
    for u, v, w in product(first, second, third):
        verify(scalar_part(mul(mul(u, v), w), 0))
    bad = [mul(g, p) for g in second]
    verify(bundle(bad))
    reject(all(scalar_part(mul(mul(u, v), w), 0)
               for u, v, w in product(first, second, bad)))


def slices():
    # The same commutator works for every third input, even when it
    # vanishes. Include a nonorthogonal pair and both parallel signs.
    for v in (A, scale(-1, A), B, add(scale(Q(3, 5), A), scale(Q(4, 5), B))):
        vu = mul(v, A)
        comm = scale(Q(1, 2), add(mul(A, v), scale(-1, vu)))
        for w in QUAT:
            products = [w, mul(A, w), mul(v, w), mul(mul(A, v), w)]
            t, a, b, h = [g[0][0] for g in products]
            verify(all(scalar_part(g, g[0][0]) for g in products))
            rhs = add(scale(h, eye(4)), scale(b, A), scale(-a, v), scale(-t, vu))
            verify(mul(comm, w) == rhs)
            verify(mul(rhs, transpose(rhs)) == mul(comm, transpose(comm)))
            if w == eye(4) and v == B:
                reject(rhs == scale(-t, mul(A, v)))
    for x, y in product(range(-2, 3), repeat=2):
        col = add(scale(x, eye(4)), scale(y, A))
        verify(mul(transpose(col), col) == scale(x*x+y*y, eye(4)))

    # Complex phases as rational rotations, so adjoint is transpose.
    def rot(x, y, d):
        return add(scale(Q(x, d), I), scale(Q(-y, d), J))
    def tangent(g):
        return tuple((*zero, *r) for r in g) + tuple(
            (*r, *zero) for r in scale(-1, transpose(g)))
    zero = (0, 0)
    p = rot(3, 4, 5)
    phase = add(scale(Q(3, 5), eye(4)), scale(Q(-4, 5), kron(Z, J)))
    for s, t in product((-1, 1), repeat=2):
        u, v = rot(5, 12*s, 13), rot(8, 15*t, 17)
        h = (3*(40+180*s*t)-4*(96*s-75*t))/Q(5*13*17)
        coeff = {(0, 0, 0): Q(3, 5), (1, 1, 0): Q(-5, 13),
                 (1, 0, 1): Q(-8, 17), (0, 1, 1): -h}
        blocks = [tangent(g) for g in (I, mul(p, u), mul(p, v))]
        for key in product(range(2), repeat=3):
            m = phase
            for bit, g in reversed(list(zip(key, blocks))):
                if bit:
                    m = mul(g, m)
            verify(scalar_part(m, coeff.get(key, 0)))
        reject(h == mul(mul(p, u), v)[0][0])


def rank(a):
    rows = [list(map(Q, r)) for r in a]
    n = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(n, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[n], rows[pivot] = rows[pivot], rows[n]
        for i in range(n+1, len(rows)):
            factor = rows[i][j] / rows[n][j]
            rows[i] = [x-factor*y for x, y in zip(rows[i], rows[n])]
        n += 1
    return n


def gaps():
    for dims in ((2, 3, 3), (3, 3, 4), (4, 4, 4), (2, 3, 9)):
        # Coefficient l1 bound and evaluation at the zeroth triple coincide.
        t = {(0, 0, 0): 1}
        verify(sum(map(abs, t.values())) == t[0, 0, 0] == 1)
        labels = [(i, j) for i, d in enumerate(dims) for j in range(1, d)]
        def entry(i, j, k, l):
            if i == k:
                return int(j == l)
            key = [0]*3
            key[i], key[k] = j, l
            return -t.get(tuple(key), 0)
        verify(rank([[entry(*x, *y) for x in labels] for y in labels]) >= 5)
    # Two identical planes have rank two and all mixed volumes zero.
    # Adding independent tangent directions can violate the rank test
    # even though each within-list Gram matrix is an identity.
    for labels, expected in [((0, 0, 1, 0, 1), 2), ((2, 0, 1, 0, 1), 3),
                             ((3, 0, 1, 0, 2), 4)]:
        gram = [[int(i == j) for j in labels] for i in labels]
        verify(rank(gram) == expected)
    # For a=b=0 the two phase factors are independently +/-i.
    def possible_pair(c, h):
        return any(-s*t*c == h for s, t in product((-1, 1), repeat=2))
    reject(possible_pair(Q(1, 2), 0))
    verify(possible_pair(Q(1, 2), -Q(1, 2)))


def distances():
    # Interpolate the degree <= 6 slice identity at ten distinct d.
    # A rational point on the unit circle also makes mu rational.
    last = -1
    for j in range(10):
        r = Q(j, 36)
        d, c = 2*r/(1+r*r), (1-r*r)/(1+r*r)
        s = 4*d*(1-d*d)
        g, mu = 1-2*d*d, 2*d*c
        verify(0 <= d <= Q(1, 2) and last < s and g >= d)
        last = s
        verify(g*g+mu*mu == 1 and mu*c+g*d == s-d)
        verify(2*d*d*(1+g) == 1-g*g)
        verify((s-d)**2+d*d-2*g*d*(s-d) == 1-g*g)
        v = add(scale(-g, A), scale(mu, B))
        # W0 = (s-d) + c*(1-4d^2)*k, W1 = -d*i - c*j
        w0 = add(scale(s-d, eye(4)), scale(c*(1-4*d*d), QUAT[3]))
        w1 = add(scale(-d, A), scale(-c, B))
        verify(bundle([eye(4), v]) and bundle([w0, w1]))
        for x, y in ((1, 0), (0, 1), (1, -1)):
            w = add(scale(x, w0), scale(y, w1))
            m = (((s-d)*x, d*y), (d*y, d*x))
            for i, k in product(range(2), repeat=2):
                coeff = mul(mul((eye(4), A)[i], (eye(4), v)[k]), w)
                verify(scalar_part(coeff, m[i][k]))
            error = add(m, ((-s*x, 0), (0, 0)))
            verify(mul(error, error) == scale(d*d*(x*x+y*y), I))
            if d*x*y:
                bad = ((error[0][0], -d*y), error[1])
                reject(mul(bad, transpose(bad)) == scale(d*d*(x*x+y*y), I))
        if d:
            reject(2*d*d*(1-g) == 1-g*g)
            reject((s-d)**2+d*d+2*g*d*(s-d) == 1-g*g)
    # The terminal slice is diag(1,1/2) and the off-diagonal
    # entries of the other slice are 1/2. Check both coefficients.
    d = g = Q(1, 2)
    verify(4*d*(1-d*d) == Q(3, 2))
    verify(1+d*d-2*g*d == 2*d*d*(1+g) == 1-g*g)
    verify(4*Q(1, 4) == 1 and 4*(Q(1, 64)-Q(1, 4)**3) == 0)
    for j in range(6, 17):
        s = Q(j, 4)
        for x, y in ((1, 0), (Q(3, 5), Q(4, 5)), (0, 1)):
            err = (((1-s)*x, d*y), (d*y, d*x))
            slack = add(scale((s-1)**2, I), scale(-1, mul(err, err)))
            verify(min(slack[0][0], slack[1][1]) >= 0 and
                   slack[0][0]*slack[1][1] >= slack[0][1]**2)

    # Endpoint lambda = -1. Use four skew Clifford generators for n=3.
    u, h, j1, j2 = kron(J, eye(4)), kron(Z, A), kron(Z, B), kron(Z, QUAT[3])
    for k, c in [(0, 1), (Q(3, 5), Q(4, 5)), (1, 0)]:
        for sign in (-1, 1):
            w = [add(scale(sign*k, eye(8)), scale(c, h)), j1, j2]
            verify(bundle(w) and bundle([eye(8), u]))
            for a, b, j in product(range(2), range(2), range(3)):
                coeff = mul(mul((eye(8), u)[a], (eye(8), u)[b]), w[j])
                verify(scalar_part(coeff, sign*k*(-1)**a if a == b and not j else 0))
            # Replacing the last generator by U still gives a bundle
            # but creates an unwanted entry in the first column.
            verify(bundle([w[0], j1, u]))
            reject(scalar_part(mul(u, u), 0))
    for s in map(Q, range(-16, 17)):
        s /= 5
        k = min(abs(s)/2, 1)
        verify(max(abs(s)-k, k) == max(abs(s)/2, abs(s)-1))
        if abs(s) > 2:
            reject(abs(s)/2 <= 1)

    # x in <1,i>, y in <1,j,k>. The norm identity is quadratic
    # separately in each coordinate and s, so this is a full grid.
    def quat(coords):
        return add(*(scale(c, g) for c, g in zip(coords, QUAT)))
    for a, b, c, f, h in product((-1, 0, 1), repeat=5):
        xy = mul(quat((a, b)), quat((c, 0, f, h)))
        for s in (0, 1, 3):
            err = add(xy, scale(-s*a*c, eye(4)))
            sq = (a*a+b*b)*(c*c+f*f+h*h) + s*(s-2)*(a*c)**2
            verify(mul(err, transpose(err)) == scale(sq, eye(4)))
    verify(scalar_part(mul(mul(A, B), QUAT[3]), -1))
    reject(scalar_part(mul(mul(A, B), QUAT[3]), 0))
    for j in range(5, 13):
        s = Q(j, 4)
        k = 1/(4-s)
        verify(1+2*s*k-s*(4-s)*k*k == 4/(4-s))
        for p in (-1, 0, 1):
            for q in (0, 1-p*p):
                v2 = 4-s-p*p-q
                verify(s-2*p+v2-1 == 4-(1+p)**2-q >= 0)

    # The (3,3,3) sextic for the common complex line and orthogonal
    # remaining tangents. Recover its Gram matrix independently from
    # the four-dimensional projection and the three scalar slices.
    for x in product((-1, 0, 1), repeat=3):
        left = quat(x)
        for s in (1, 2, 3):
            images = [mul(left, g) for g in (eye(4), A, QUAT[3])]
            rows = tuple(tuple(mul(v, z)[0][0] - s*x[0]*(i == j == 0)
                               for j, v in enumerate(images))
                         for i, z in enumerate(QUAT[:3]))
            p = tuple(v[0][0] for v in images)
            q = tuple(mul(v, QUAT[3])[0][0] for v in images)
            gram = mul(transpose(rows), rows)
            norm2 = sum(t*t for t in x)
            slack = add(scale(norm2, eye(3)), scale(-1, gram))
            a = s*x[0]
            verify(slack == tuple(tuple(q[i]*q[j]+a*(p[i]*(j == 0)+p[j]*(i == 0))
                                        - a*a*(i == j == 0) for j in range(3))
                                  for i in range(3)))
            if x[0]:
                reject(slack[0][0] == q[0]**2 + 2*a*p[0])
            # At l=s+1 the triangle inequality guarantees feasibility.
            verify(determinant(add(slack, scale(s*(s+2)*norm2, eye(3)))) >= 0)


def continuant_terms(y, q):
    # Sparse integer coefficients. Monomials encode exponents as base-4
    # digits, so multiplication adds keys (all exponents are <= 2).
    prev, cur = Counter(), Counter({0: 1})
    for i, v in enumerate(y):
        nxt = Counter({k+v: c for k, c in cur.items()})
        for k, c in prev.items():
            nxt[k+q[i-1]] -= c
        prev, cur = cur, nxt
    return cur


def cycle_identity(m):
    # Enumerate sets of disjoint sides directly, independent of the
    # continuant recurrence on 3,...,m and its two principal minors.
    y = [4**i for i in range(m)]
    q = [4**(m+i) for i in range(m)]
    t = 4**(2*m)
    f = Counter({t: -2})
    for mask in range(1 << m):
        edges = [i for i in range(m) if mask >> i & 1]
        used = {v for i in edges for v in (i, (i+1) % m)}
        if len(used) == 2*len(edges):
            key = sum(q[i] for i in edges) + sum(y[i] for i in range(m) if i not in used)
            f[key] += (-1)**len(edges)
    den = continuant_terms(y[2:], q[2:])
    left = continuant_terms(y[3:], q[3:])
    right = continuant_terms(y[2:-1], q[2:])
    verify({k-y[2]: v for k, v in den.items() if k//y[2] % 4} == left)
    verify(left[sum(y[3:])] == 1)

    def shifted(v, edge, minor):
        out = Counter({k+v: c for k, c in den.items()})
        for k, c in minor.items():
            out[k+edge] -= c
        return out

    def times(a, b, shift=0):
        out = Counter()
        for i, x in a.items():
            for j, z in b.items():
                out[i+j+shift] += x*z
        return out

    lhs = times(den, f)
    rhs = times(shifted(y[0], q[-1], right), shifted(y[1], q[1], left))
    rhs.subtract(times(den, den, q[0]))
    rhs.subtract({k+t: 2*c for k, c in den.items()})
    route = sum(q[1:])
    rhs[route] -= 1
    verify(lhs == rhs)
    rhs[route] += 1
    reject(lhs == rhs)
    rhs[route] -= 1
    rhs.update({k+t: 4*c for k, c in den.items()})
    reject(lhs == rhs)


def determinant(matrix):
    # Fraction-free Bareiss elimination with row swaps.
    a = [list(row) for row in matrix]
    n = len(a)
    sign = prev = 1
    for k in range(n-1):
        if not a[k][k]:
            pivot = next((i for i in range(k+1, n) if a[i][k]), None)
            if pivot is None:
                return 0
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j], rem = divmod(a[k][k]*a[i][j]-a[i][k]*a[k][j], prev)
                assert rem == 0
        prev = a[k][k]
    return sign*a[-1][-1]


def cycle_pencil(y, sides):
    n = 4*len(y)
    a = [[0]*n for _ in range(n)]
    for i, g in enumerate(sides):
        for j, k in product(range(4), repeat=2):
            row, col = 4*i+j, (4*(i+1)+k) % n
            a[row][row] = y[i]
            a[row][col] = a[col][row] = -g[j][k]
    return a


def polygons():
    def path(y, q):
        prev, cur = 0, 1
        for i, v in enumerate(y):
            prev, cur = cur, v*cur-(q[i-1]*prev if i else 0)
        return cur

    for m in range(3, 13):
        cycle_identity(m)
        # The final two noncommuting generators have product AB.
        # Swapping them reverses the scalar term of the whole cycle.
        sides = [add(eye(4), QUAT[3])] + [scale((-1)**j*(j+1), eye(4))
                                          for j in range(1, m-2)] + [A, B]
        q = [sum(v*v for v in g[0]) for g in sides]
        prod = eye(4)
        for g, sq in zip(sides, q):
            verify(mul(g, transpose(g)) == scale(sq, eye(4)))
            prod = mul(prod, g)
        t = prod[0][0]
        verify(t != 0 and scalar_part(prod, t))
        for c in (0, -3, 17):
            y = [17, 23, c, *range(25, 25+m-3)]
            den = path(y[2:], q[2:])
            left = path(y[3:], q[3:])
            right = path(y[2:-1], q[2:])
            verify(left != 0 and den == c*left + path([0]+y[3:], q[2:]))
            f = path(y, q)-q[-1]*path(y[1:-1], q[1:])-2*t
            pencil = cycle_pencil(y, sides)
            verify(determinant(pencil) == f**4)
            verify(determinant([r[8:] for r in pencil[8:]]) == den**4)
            if den:
                route = eye(4)
                for g in sides[1:]:
                    route = mul(transpose(g), route)
                edge = add(sides[0], scale(Q(1, den), route))
                reduced = (y[0]-Q(q[-1]*right, den))*(y[1]-Q(q[1]*left, den))
                verify(mul(edge, transpose(edge)) == scale(reduced-Q(f, den), eye(4)))
            if c == 17:
                reject(determinant(cycle_pencil(y, sides[:-2]+[B, A])) == f**4)
                reject((f+4*t)**4 == f**4)
        # Force a singular internal chain by clearing the affine root
        # in the first internal row and column via a diagonal congruence.
        left = path(y[3:], q[3:])
        const = path([0]+y[3:], q[2:])
        y[2] = -const*left
        scaled = sides.copy()
        for i in (1, 2):
            scaled[i] = scale(left, scaled[i])
        pencil = cycle_pencil(y, scaled)
        verify(determinant([r[8:] for r in pencil[8:]]) == 0)
        y[2] = Q(-const, left)
        f = path(y, q)-q[-1]*path(y[1:-1], q[1:])-2*t
        verify(determinant(pencil) == (left*left*f)**4)


def ring(m, ears):
    edges = [(i, (i+1) % m) for i in range(m)]
    for j in range(ears):
        edges.extend([(j, m+j), ((j+1) % m, m+j)])
    return edges


def matchings(n, edges):
    out = Counter()
    def visit(k, free, sign):
        if k == len(edges):
            out[free] += sign
            return
        visit(k+1, free, sign)
        pair = frozenset(edges[k])
        if pair <= free:
            visit(k+1, free-pair, -sign)
    visit(0, frozenset(range(n)), 1)
    return out


def coefficients(m, ears):
    # Independent transfer via the differential operators in the paper.
    # Split on the closing edge and transfer along the open chain.
    def chain(start, stop):
        prev, cur = Counter(), Counter({frozenset(): 1})
        for i in range(start, stop):
            nxt = Counter({key | {i}: c for key, c in cur.items()})
            nxt.subtract(prev)
            prev, cur = cur, nxt
        return cur
    poly = chain(0, m)
    poly.subtract(chain(1, m-1))
    for i in range(ears):
        result = Counter()
        for term, c in poly.items():
            result[term | {m+i}] += c
            for v in {i, (i+1) % m} & term:
                result[term - {v}] -= c
        poly = result
    poly[frozenset(range(m, m+ears))] -= 1
    return poly


def elimination():
    # Each variable has degree <=2 after clearing denominators. Include
    # zero denominators and degenerate squared lengths in both grids.
    grid = (-1, 0, 1)
    for a, b, c, p, q, r, t in product(grid, repeat=7):
        f = a*b*c - p*c - q*a - r*b - 2*t
        verify(c*f == (a*c-r)*(b*c-q)-p*c*c-2*t*c-q*r)
    escaped = [True]*4
    for a, b, c, d, p, q, r, s, t in product(grid, repeat=9):
        f = (a*b*c*d - p*c*d - q*d*a - r*a*b - s*b*c
             + p*r + q*s - 2*t)
        den = c*d-r
        reduced = (a*den-s*c)*(b*den-q*d)-p*den**2-2*t*den-q*r*s
        verify(den*f == reduced)
        for i, error in enumerate((-p*r, -q*s, 4*t, (p-q)*(c*d-d*a))):
            escaped[i] &= den*(f+error) == reduced
    for survived in escaped:
        reject(survived)

    # A weighted three-edge path with a negative effective length.
    for x, y in product(grid, repeat=2):
        m = x*y-9
        u, left, right = Q(30, m), Q(4*y, m), Q(25*x, m)
        verify(left*right-u*u == Q(100, m))
        verify(u < 0)
        reject(u == Q(30, abs(m)))


def ring_blocks():
    # A repeated Gram vector makes the first side singular. Check its
    # kernel and a signed effective length against both orientations.
    gram = ((1, 1), (1, 1))
    kernel = ((1,), (-1,))
    verify(rank(gram) == 1 and mul(gram, kernel) == ((0,), (0,)))
    verify(mul(((-1, -1),), kernel) == ((0,),))
    reject(mul(((-1, 1),), kernel) == ((0,),))
    for m, x, y, den in product((3, 4), (-2, 0, 1), (-1, 0, 2), (-3, 1, 5)):
        sides = [add(scale(x, A), scale(y, A)), B, QUAT[3]]
        if m == 4:
            sides.append(eye(4))
        # Forward product A B (A B) = -I. Traverse the other route
        # backwards, independently of the scalar completion.
        route = eye(4)
        for g in reversed(sides[1:]):
            route = mul(route, transpose(g))
        edge = add(sides[0], scale(Q(1, den), route))
        squared = mul(edge, transpose(edge))
        expected = scale((x+y-Q(1, den))**2, eye(4))
        verify(squared == expected)
        if x+y:
            wrong = add(sides[0], scale(Q(1, den), transpose(route)))
            reject(mul(wrong, transpose(wrong)) == expected)

    # When the quadratic coefficient vanishes, nonzero cycle weight
    # makes the completed square negative on one side of the line.
    for t in (-1, 1):
        reject(all(1+2*t*r >= 0 for r in (-1, 1)))


def seven_vertex_table():
    # The closed coefficient formulas in the last section, independent
    # of both the matching recursion and the differential operators.
    out = Counter()
    def term(c, *indices):
        out[frozenset(indices)] += c
    term(1, *range(7))
    term(1, 4, 5, 6)
    for i in range(4):
        term(-1, i, (i+1) % 4, 4, 5, 6)
        term(-1, i)
    for i in range(3):
        ears = {4, 5, 6} - {4+i}
        for j in range(4):
            term(1, j, *ears)
        for j in (i, i+1):
            term(-1, j, (i+2) % 4, (i+3) % 4, *ears)
        term(-2, 4+i)
    for j in (1, 2, 3):
        term(1, 4, 0, j)
    for j in (0, 1, 2):
        term(1, 6, 3, j)
    for j, k in product((0, 1), (2, 3)):
        term(1, 5, j, k)
    return out


def polynomials():
    for m, s in [(m, 3) for m in range(3, 13)] + [(4, 4)]:
        p = matchings(m+s, ring(m, s))
        top = frozenset(range(m, m+s))
        p[top] -= 2*Q(1, 2)
        expected = coefficients(m, s)
        verify(all(Q(v).denominator == 1 for v in p.values()))
        closed = seven_vertex_table() if (m, s) == (4, 3) else None
        for mask in range(1 << (m+s)):
            key = frozenset(j for j in range(m+s) if mask & (1 << j))
            verify(p[key] == expected[key])
            if closed is not None:
                verify(p[key] == closed[key])
        print(f"  ring ({m},{s}): {sum(bool(v) for v in p.values())} nonzero terms")
        if (m, s) == (4, 3):
            verify(p[top] == 1)
            verify(all(p[frozenset({j})] == -1 for j in range(4)))
            verify(all(p[frozenset({j})] == -2 for j in range(4, 7)))
        p[top] += 2
        reject(p == expected)
        reject(matchings(m+s, ring(m, s)[1:]) == expected)


def components(adj, vertices):
    left = set(vertices)
    while left:
        seen = {left.pop()}
        stack = list(seen)
        while stack:
            new = adj[stack.pop()] & left
            left -= new
            seen |= new
            stack.extend(new)
        yield seen


def k4_minor(adj):
    # Extend any four branch sets to a partition by connectivity.
    n = len(adj)
    for assignment in product(range(4), repeat=n):
        if assignment[0] or len(set(assignment)) < 4:
            continue
        groups = [{v for v, k in enumerate(assignment) if k == i}
                  for i in range(4)]
        if all(len(list(components(adj, g))) == 1 for g in groups) and all(
                any(adj[v] & h for v in g) for g, h in combinations(groups, 2)):
            return True
    return False


def parallel(adj):
    # Remove candidate poles. Each remaining component with its incident
    # pole edges must be a path or one bundle with two optional tails.
    vertices = set(range(len(adj)))
    for l, r in combinations(vertices, 2):
        parts = list(components(adj, vertices-{l, r}))
        if len(parts) + (r in adj[l]) < 2:
            continue
        for part in parts:
            deg = {v: len(adj[v]) for v in part}
            deg.update({v: len(adj[v] & part) for v in (l, r)})
            # Suppress a unique tail from each pole up to the bundle.
            ends = []
            for v in (l, r):
                prev = None
                while deg[v] == 1 or (prev is not None and deg[v] == 2):
                    choices = (adj[v] & set(deg)) - {prev}
                    if v in (l, r):
                        choices &= part
                    if not choices:
                        break
                    prev, v = v, min(choices)
                    if v in (l, r):
                        break
                ends.append(v)
            if all(deg[v] == 2 for v in part) and deg[l] == deg[r] == 1:
                continue
            a, b = ends
            if a == b or any(deg[v] != 2 for v in part-{a, b}):
                break
            if deg[a] - (a in part) != deg[b] - (b in part):
                break
            # Every residual chain between bundle ends must cross.
            sub = part-{a, b}
            cross = int(b in adj[a] and {a, b} != {l, r})
            for chain in components(adj, sub):
                if adj[a] & chain and adj[b] & chain:
                    cross += 1
            if cross < 2 or cross != deg[a] - (a in part):
                break
        else:
            return True
    return False


def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def catalogue(n):
    # Expand the paper's unordered path lists instead of filtering by
    # connectivity or minors. Lengths here count edges, including tails.
    def expand(core, sides):
        edges = []
        v = core
        for i, lengths in enumerate(sides):
            for length in lengths:
                path = [i, *range(v, v+length-1), (i+1) % core]
                edges.extend(zip(path, path[1:]))
                v += length-1
        assert v == n
        return edges

    yield ring(n, 0)
    bundles = {3: [], 4: [(0, 1, 1)],
               5: [(0, 1, 2), (1, 1, 1), (0, 1, 1, 1)],
               6: [(0, 1, 3), (0, 2, 2), (1, 1, 2), (0, 1, 1, 2),
                   (1, 1, 1, 1), (0, 1, 1, 1, 1)]}
    for parts in bundles[n]:
        yield expand(2, [tuple(i+1 for i in parts)])
    single, double = (1,), (1, 2)
    if n == 5:
        yield expand(3, [double, double, single])
    if n == 6:
        yield expand(3, [double, double, (2,)])
        for changed in ((1, 3), (2, 2), (1, 2, 2)):
            yield expand(3, [double, changed, single])
        yield ring(3, 3)
        square = expand(4, [double, single, double, single])
        yield square
        yield square + [(0, 2)]
        yield expand(4, [double, single, single, double]) + [(0, 2)]


def support_blocks(adj, vertices):
    # Split a positive support at cut vertices, retaining isolated
    # vertices and bridges as the one- and two-vertex base cases.
    for v in vertices:
        parts = list(components(adj, vertices-{v}))
        if len(parts) > 1:
            for part in parts:
                yield from support_blocks(adj, part | {v})
            return
    yield vertices


def zero_lengths():
    for n in range(3, 7):
        for edges in catalogue(n):
            # Every proper support, including deletions from the sun.
            for mask in range((1 << len(edges))-1):
                adj = adjacency(n, (e for k, e in enumerate(edges) if mask & (1 << k)))
                covered = 0
                for component in components(adj, range(n)):
                    for block in support_blocks(adj, component):
                        covered += sum(len(adj[v] & block) for v in block)
                        if len(block) > 2:
                            index = {v: i for i, v in enumerate(block)}
                            sub = [{index[w] for w in adj[v] & block} for v in block]
                            verify(parallel(sub))
                verify(covered == 2*mask.bit_count())


def graphs():
    for n, expected in [(3, [1, 0, 0, 0]), (4, [1, 1, 0, 0]),
                        (5, [1, 3, 1, 0]), (6, [1, 6, 5, 3])]:
        vertices = set(range(n))
        pairs = list(combinations(range(n), 2))
        seen = set()
        listed = [tuple(sorted(tuple(sorted(edge)) for edge in edges))
                  for edges in catalogue(n)]
        verify(len(set(listed)) == len(listed) == sum(expected))
        counts = Counter()
        failures = []
        labeled = 0
        for m in range(n, len(pairs)+1):
            for edges in combinations(pairs, m):
                if edges in seen:
                    continue
                adj = adjacency(n, edges)
                if min(map(len, adj)) < 2 or any(
                        len(list(components(adj, vertices-{v}))) != 1
                        for v in vertices):
                    continue
                orbit = {tuple(sorted((min(p[i], p[j]), max(p[i], p[j]))
                                      for i, j in edges))
                         for p in permutations(range(n))}
                seen.update(orbit)
                minor = k4_minor(adj)
                verify(len(orbit.intersection(listed)) == int(not minor))
                if minor:
                    continue
                labeled += len(orbit)
                counts[sum(len(a) > 2 for a in adj)] += 1
                ok = parallel(adj)
                for copy in orbit:
                    verify(parallel(adjacency(n, copy)) == ok)
                if not ok:
                    failures.append(adj)
        verify(counts == Counter(dict(zip((0, 2, 3, 4), expected))))
        verify(len(failures) == (n == 6))
        for adj in failures:
            high = {v for v in vertices if len(adj[v]) == 4}
            verify(len(high) == 3 and all(high-{v} <= adj[v] for v in high))
            verify({frozenset(adj[v]) for v in vertices-high} == {
                frozenset(high-{v}) for v in high})
        print(f"  n={n}: {sum(counts.values())} classes, {labeled} labeled, "
              f"{len(failures)} exceptions")
    verify(parallel(adjacency(6, ring(3, 3)[1:])))
    reject(parallel(adjacency(6, ring(3, 3))))
    # A second diagonal creates K4, even after subdividing one edge.
    diamond = ring(4, 0) + [(0, 2)]
    verify(not k4_minor(adjacency(4, diamond)))
    reject(not k4_minor(adjacency(4, diamond + [(1, 3)])))
    reject(not k4_minor(adjacency(5, diamond + [(1, 4), (4, 3)])))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate assertions.")
    for check in (matrices, slices, gaps, distances, elimination,
                  ring_blocks, polygons, polynomials,
                  graphs, zero_lengths):
        before = totals.copy()
        check()
        delta = totals - before
        print(f"PASS {check.__name__}: {delta['checks']} checks, "
              f"{delta['mutations']} mutations rejected")
    print(f"PASS: {totals['checks']} exact checks, {totals['mutations']} mutations rejected")
