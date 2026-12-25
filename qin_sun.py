import math

import sympy
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from sympy.ntheory import primerange
from sympy.ntheory.primetest import isprime as _sympy_isprime


def _factor_unique(m):
    factors = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            factors.append(d)
            while m % d == 0:
                m //= d
        d += 1 if d == 2 else 2
    if m > 1:
        factors.append(m)
    return factors


def _primitive_root(p):
    if p == 2:
        return 1
    factors = _factor_unique(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in factors):
            return g
    raise ValueError('no primitive root')


def _bareiss_det(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        pivot = None
        for i in range(k, n):
            if a[i][k] != 0:
                pivot = i
                break
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                num = a[i][j] * piv - aik * a[k][j]
                a[i][j] = num // prev
        prev = piv
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1]


class PeriodRing:
    def __init__(self, d, ell, n):
        self.d = d
        self.m = d // 2
        self.ell = ell
        self.w = (ell - 1) // d
        self.g = _primitive_root(ell)
        self.h_set = {pow(self.g, d * k, ell) for k in range(self.w)}
        self.cosets = []
        for i in range(d):
            n_i = pow(n % ell, i, ell)
            self.cosets.append({(n_i * h) % ell for h in self.h_set})
        self.index = {}
        for i, c in enumerate(self.cosets):
            for a in c:
                self.index[a] = i
        self.eta0_eta = []
        for s in range(d):
            coeff = [0] * d
            zero = 0
            for a in self.cosets[0]:
                for b in self.cosets[s]:
                    t = (a + b) % ell
                    if t == 0:
                        zero += 1
                    else:
                        coeff[self.index[t]] += 1
            self.eta0_eta.append([c // self.w - zero for c in coeff])
        self.one = [-1] * d
        self.mul_rows = []
        for i in range(d):
            row = []
            for j in range(d):
                s = (j - i) % d
                for k, c in enumerate(self.eta0_eta[s]):
                    if c:
                        row.append((j, (k + i) % d, c))
            self.mul_rows.append(row)
        self.theta_coeffs = self._stickelberger()

    def _stickelberger(self):
        s = [0] * self.d
        for j in range(self.d):
            c = self.cosets[(-j) % self.d]
            s[j] = sum(1 for a in c if 2 * a > self.ell)
        a = [s[j] - s[j + self.m] for j in range(self.m)]
        coeffs = [0] * self.d
        for j in range(self.m):
            coeffs[j] = a[j]
            coeffs[j + self.m] = -a[j]
        return coeffs

    def theta_nonzero(self):
        return any(self.theta_coeffs)

    def mul(self, x, y, mod=None):
        d = self.d
        res = [0] * d
        for i in range(d):
            xi = x[i]
            if xi == 0:
                continue
            yi = y
            for j, k, c in self.mul_rows[i]:
                yj = yi[j]
                if yj:
                    res[k] += xi * yj * c
        if mod is not None:
            res = [v % mod for v in res]
        return res

    def sigma(self, x, mod=None):
        d = self.d
        out = [x[(i - 1) % d] for i in range(d)]
        if mod is not None:
            out = [v % mod for v in out]
        return out

    def bar(self, x, mod=None):
        d = self.d
        m = self.m
        out = [x[(i - m) % d] for i in range(d)]
        if mod is not None:
            out = [v % mod for v in out]
        return out

    def mul_matrix(self, x):
        d = self.d
        cols = []
        for j in range(d):
            e = [0] * d
            e[j] = 1
            cols.append(self.mul(x, e))
        return [[cols[j][i] for j in range(d)] for i in range(d)]

    def norm(self, x):
        if all(v == 0 for v in x):
            return 0
        return abs(_bareiss_det(self.mul_matrix(x)))

    def min_poly_eta0(self):
        d = self.d
        cols = []
        for j in range(d):
            e = [0] * d
            e[j] = 1
            cols.append(self.mul([1] + [0] * (d - 1), e))
        M = Matrix([[cols[j][i] for j in range(d)] for i in range(d)])
        poly = M.charpoly('x')
        coeffs = [int(c) for c in poly.all_coeffs()]
        return coeffs

    def pow(self, x, e, mod):
        res = [(-1) % mod] * self.d
        base = [v % mod for v in x]
        while e:
            if e & 1:
                res = self.mul(res, base, mod)
            base = self.mul(base, base, mod)
            e >>= 1
        return res


def _find_conductor(d, n, max_ell=4096):
    step = 2 * d
    ell = d + 1
    for cand in primerange(ell, max_ell + 1):
        if (cand - ell) % step != 0:
            continue
        if cand == n or n % cand == 0:
            continue
        if pow(n % cand, (cand - 1) // 2, cand) == cand - 1:
            return cand
    return None


def _roots_mod_poly(coeffs, p):
    roots = []
    for x in range(p):
        val = 0
        for c in coeffs:
            val = (val * x + c) % p
        if val == 0:
            roots.append(x)
    return roots


def _prime_ideal_basis(ring, p, root):
    d = ring.d
    v = [root] * d
    v[0] = (v[0] + 1) % p
    gens = []
    for j in range(d):
        e = [0] * d
        e[j] = p
        gens.append(e)
    mat_v = ring.mul_matrix(v)
    for j in range(d):
        gens.append([mat_v[i][j] for i in range(d)])
    M = Matrix(d, len(gens), lambda i, j: gens[j][i])
    H = hermite_normal_form(M)
    return H


def _cols(H):
    d = H.shape[0]
    return [[int(H[i, j]) for i in range(d)] for j in range(H.shape[1])]


def _ideal_mul(ring, B1, B2):
    d = ring.d
    gens = []
    for v in _cols(B1):
        for w in _cols(B2):
            gens.append(ring.mul(v, w))
    M = Matrix(d, len(gens), lambda i, j: gens[j][i])
    return hermite_normal_form(M)


def _ideal_pow(ring, B, e):
    d = ring.d
    res = Matrix.eye(d)
    base = B
    while e:
        if e & 1:
            res = _ideal_mul(ring, res, base)
        e >>= 1
        if e:
            base = _ideal_mul(ring, base, base)
    return res


def _shift_ideal(ring, B, l):
    d = ring.d
    cols = _cols(B)
    shifted = []
    for v in cols:
        out = [v[(i - l) % d] for i in range(d)]
        shifted.append(out)
    M = Matrix(d, d, lambda i, j: shifted[j][i])
    return hermite_normal_form(M)


def _find_generator(ring, J, target_norm):
    d = ring.d
    L_rows = J.T.lll()
    rows = [[int(L_rows[i, j]) for j in range(d)] for i in range(d)]
    best = None
    best_norm = None
    for v in rows:
        nv = ring.norm(v)
        if nv == target_norm:
            return v
        if best_norm is None or nv < best_norm:
            best_norm = nv
            best = v
    if d <= 4:
        coeff_range = (-1, 0, 1)
        cur = [[0] * d]
        for _ in range(d):
            nxt = []
            for vec in cur:
                for c in coeff_range:
                    nxt.append([vec[i] + c * rows[_][i] for i in range(d)])
            cur = nxt
        for v in cur[1:]:
            if ring.norm(v) == target_norm:
                return v
    else:
        for i in range(d):
            for j in range(i + 1, d):
                for s in (-1, 1):
                    v = [rows[i][k] + s * rows[j][k] for k in range(d)]
                    if ring.norm(v) == target_norm:
                        return v
    return best


def _unit_mod_n(ring, p, B, n):
    d = ring.d
    coeffs = ring.theta_coeffs
    min_e = min(coeffs)
    Bshift = max(0, -min_e)
    if Bshift == 0:
        return None
    if p % n == 0:
        return None
    J = Matrix.eye(d)
    for l in range(d):
        e = coeffs[l] + Bshift
        if e == 0:
            continue
        p_l = _shift_ideal(ring, B, l)
        J = _ideal_mul(ring, J, _ideal_pow(ring, p_l, e))
    target = pow(p, d * Bshift)
    gamma = _find_generator(ring, J, target)
    inv = pow(pow(p, Bshift, n), -1, n)
    return [(c * inv) % n for c in gamma]


def _split_prime_candidates(ring, n, limit=2000):
    ell = ring.ell
    h = ring.h_set
    for p in primerange(2, limit + 1):
        if p == ell or p == 2 or p == n:
            continue
        if n % p == 0:
            raise ZeroDivisionError
        if p % ell in h:
            yield p


def _frobenius_layer_ok(n, d, ell, max_primes=3):
    ring = PeriodRing(d, ell, n)
    if not ring.theta_nonzero():
        return True
    min_t = 1
    q = ell
    threshold = (1 << (d + 2)) * ell
    while q <= threshold:
        q *= ell
        min_t += 1
    E = 2 * q
    poly = ring.min_poly_eta0()
    tested = 0
    try:
        candidates = list(_split_prime_candidates(ring, n, 2000))
    except ZeroDivisionError:
        return False
    for p in candidates:
        roots = _roots_mod_poly(poly, p)
        if len(roots) != d:
            continue
        B = _prime_ideal_basis(ring, p, roots[0])
        if abs(_bareiss_det([[int(B[i, j]) for j in range(d)] for i in range(d)])) != p:
            continue
        u = _unit_mod_n(ring, p, B, n)
        if u is None:
            continue
        z = ring.pow(u, E, n)
        lhs = ring.pow(z, n, n)
        rhs = ring.sigma(z, n)
        if lhs != rhs:
            return False
        tested += 1
        if tested >= max_primes:
            break
    return True


def _strong_miller_prefix(n, bases):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def _is_perfect_power(n):
    return bool(sympy.perfect_power(n))


def qin_sun_frobenius_test(n, max_d=8, max_layers=3, max_primes=3):
    d = 2
    layer = 0
    while layer < max_layers and d <= max_d:
        ell = _find_conductor(d, n)
        if ell is not None:
            if not _frobenius_layer_ok(n, d, ell, max_primes=max_primes):
                return False
        d *= 2
        layer += 1
    return True


def qin_sun_isprime(n, max_d=4, max_layers=2, max_primes=1):
    if not isinstance(n, int):
        n = int(n)
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    if n in small:
        return True
    for p in small:
        if n % p == 0:
            return False
    if _is_perfect_power(n):
        return False
    if n < (1 << 64):
        return _strong_miller_prefix(
            n,
            (2, 325, 9375, 28178, 450775, 9780504, 1795265022),
        )
    if not _strong_miller_prefix(n, small):
        return False
    if not qin_sun_frobenius_test(n, max_d=max_d, max_layers=max_layers, max_primes=max_primes):
        return False
    return _sympy_isprime(n)
