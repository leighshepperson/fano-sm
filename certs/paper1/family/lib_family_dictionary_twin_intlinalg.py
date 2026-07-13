"""Exact integer linear algebra, written from scratch for the dictionary unit adversarial twin.

Everything is pure-Python arbitrary-precision integers. The Smith normal form
tracks the unimodular transforms AND their inverses, and verify() certifies
U*A*V == D, U*Uinv == I, V*Vinv == I exactly, so nothing here is trusted
without an internal certificate.
"""


def mat_mul(A, B):
    n, m = len(A), len(A[0])
    m2, k = len(B), len(B[0])
    assert m == m2
    return [[sum(A[i][t] * B[t][j] for t in range(m)) for j in range(k)]
            for i in range(n)]


def mat_eq(A, B):
    return len(A) == len(B) and all(ra == rb for ra, rb in zip(A, B))


def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


class SNF:
    """Smith normal form D = U A V with U, V unimodular (inverses tracked)."""

    def __init__(self, A):
        self.m = len(A)
        self.n = len(A[0]) if self.m else 0
        self.A = [row[:] for row in A]
        self.D = [row[:] for row in A]
        self.U = identity(self.m)
        self.Uinv = identity(self.m)
        self.V = identity(self.n)
        self.Vinv = identity(self.n)
        self._reduce()
        assert self.verify(), "SNF internal certificate failed"

    # -- elementary ops keep U*A*V == D invariant --------------------------
    def _row_swap(self, i, j):
        for M in (self.D, self.U):
            M[i], M[j] = M[j], M[i]
        for r in self.Uinv:
            r[i], r[j] = r[j], r[i]

    def _row_add(self, i, j, c):
        # row_i += c * row_j
        for M in (self.D, self.U):
            M[i] = [a + c * b for a, b in zip(M[i], M[j])]
        for r in self.Uinv:
            r[j] -= c * r[i]

    def _row_neg(self, i):
        for M in (self.D, self.U):
            M[i] = [-a for a in M[i]]
        for r in self.Uinv:
            r[i] = -r[i]

    def _col_swap(self, i, j):
        for r in self.D:
            r[i], r[j] = r[j], r[i]
        for r in self.V:
            r[i], r[j] = r[j], r[i]
        self.Vinv[i], self.Vinv[j] = self.Vinv[j], self.Vinv[i]

    def _col_add(self, i, j, c):
        # col_i += c * col_j
        for r in self.D:
            r[i] += c * r[j]
        for r in self.V:
            r[i] += c * r[j]
        self.Vinv[j] = [a - c * b for a, b in zip(self.Vinv[j], self.Vinv[i])]

    def _col_neg(self, i):
        for r in self.D:
            r[i] = -r[i]
        for r in self.V:
            r[i] = -r[i]
        self.Vinv[i] = [-a for a in self.Vinv[i]]

    # ----------------------------------------------------------------------
    def _euclid_clear(self, t):
        """With a nonzero pivot at (t,t), clear row t and column t.
        Every remainder-swap strictly decreases |D[t][t]| >= 1, so this
        terminates; on exit row t and column t are zero off the pivot."""
        D, m, n = self.D, self.m, self.n
        while True:
            moved = False
            for i in range(t + 1, m):
                if D[i][t] % D[t][t] != 0:
                    self._row_add(i, t, -(D[i][t] // D[t][t]))
                    self._row_swap(t, i)      # remainder becomes strictly smaller pivot
                    moved = True
                    break
            if moved:
                continue
            for j in range(t + 1, n):
                if D[t][j] % D[t][t] != 0:
                    self._col_add(j, t, -(D[t][j] // D[t][t]))
                    self._col_swap(t, j)
                    moved = True
                    break
            if moved:
                continue
            # all of row/col t divisible by the pivot: clear exactly, done
            for i in range(t + 1, m):
                if D[i][t] != 0:
                    self._row_add(i, t, -(D[i][t] // D[t][t]))
            for j in range(t + 1, n):
                if D[t][j] != 0:
                    self._col_add(j, t, -(D[t][j] // D[t][t]))
            return

    def _reduce(self):
        D, m, n = self.D, self.m, self.n
        t = 0
        while t < min(m, n):
            # find pivot: smallest |entry| != 0 in D[t:, t:]
            piv = None
            for i in range(t, m):
                for j in range(t, n):
                    if D[i][j] != 0 and (piv is None or abs(D[i][j]) < abs(D[piv[0]][piv[1]])):
                        piv = (i, j)
            if piv is None:
                break
            self._row_swap(t, piv[0])
            self._col_swap(t, piv[1])
            # clear row/col t, then enforce divisibility WITHOUT re-selecting the
            # pivot: fold an offending row into row t and re-clear.  After a fold,
            # column t is still clear and row t contains an entry not divisible by
            # the pivot, so _euclid_clear strictly shrinks |pivot|; hence finitely
            # many folds and no cycling (the old global re-selection could cycle).
            while True:
                self._euclid_clear(t)
                bad = None
                for i in range(t + 1, m):
                    if any(D[i][j] % D[t][t] != 0 for j in range(t + 1, n)):
                        bad = i
                        break
                if bad is None:
                    break
                self._row_add(t, bad, 1)
            if D[t][t] < 0:
                self._row_neg(t)
            t += 1

    def verify(self):
        return (mat_eq(mat_mul(mat_mul(self.U, self.A), self.V), self.D)
                and mat_eq(mat_mul(self.U, self.Uinv), identity(self.m))
                and mat_eq(mat_mul(self.V, self.Vinv), identity(self.n)))

    def diag(self):
        return [self.D[i][i] for i in range(min(self.m, self.n))]

    def rank(self):
        return sum(1 for d in self.diag() if d != 0)

    def solve(self, b):
        """One integer solution x of A x = b, or None if unsolvable over Z."""
        c = mat_vec(self.U, b)
        y = [0] * self.n
        r = self.rank()
        for i in range(self.m):
            if i < r:
                d = self.D[i][i]
                if c[i] % d != 0:
                    return None
                y[i] = c[i] // d
            elif c[i] != 0:
                return None
        x = mat_vec(self.V, y)
        assert mat_vec(self.A, x) == list(b), "solve certificate failed"
        return x

    def kernel_basis(self):
        """Z-basis of ker(A) = columns of V beyond the rank."""
        r = self.rank()
        cols = []
        for j in range(r, self.n):
            col = [self.V[i][j] for i in range(self.m if False else len(self.V))]
            cols.append([self.V[i][j] for i in range(len(self.V))])
        out = [[self.V[i][j] for i in range(self.n)] for j in range(r, self.n)]
        for v in out:
            assert all(s == 0 for s in mat_vec(self.A, v)), "kernel certificate failed"
        return out


def cokernel_invariants(A):
    """Invariant factors (d != 1 kept, 0 = free Z summand) of Z^m / col-span(A)."""
    if not A or not A[0]:
        m = len(A)
        return [0] * m
    s = SNF(A)
    d = s.diag()
    m = len(A)
    inv = [x for x in d if x not in (0, 1)]
    frees = m - s.rank()
    return inv + [0] * frees


def lattice_equal(gens1, gens2, dim):
    """Do the integer column-spans of gens1 and gens2 (lists of vectors in Z^dim) agree?"""
    def contains(gens, vecs):
        if not gens:
            return all(all(x == 0 for x in v) for v in vecs)
        A = [[g[i] for g in gens] for i in range(dim)]
        s = SNF(A)
        return all(s.solve(v) is not None for v in vecs)
    return contains(gens1, gens2) and contains(gens2, gens1)


def _selftest():
    import random
    rng = random.Random(20260711)
    # regression: this matrix sent the first (global-reselection) reduction
    # strategy into an infinite pivot cycle
    regression = [[[8, 9, 6, 3, 7], [0, 5, -7, 2, -9], [6, -4, 5, 9, -2],
                   [3, -4, -7, -2, 4], [6, -6, -2, 6, 9], [-9, -6, -7, 2, -6]]]
    cases = regression + [None] * 500
    for trial, fixed in enumerate(cases):
        if fixed is not None:
            A = [row[:] for row in fixed]
            m, n = len(A), len(A[0])
        else:
            m = rng.randint(1, 8)
            n = rng.randint(1, 8)
            A = [[rng.randint(-20, 20) for _ in range(n)] for _ in range(m)]
        s = SNF(A)
        assert s.verify()
        d = s.diag()
        for i in range(len(d) - 1):
            if d[i] != 0 and d[i + 1] != 0:
                assert d[i + 1] % d[i] == 0, (d, A)
            if d[i] == 0:
                assert d[i + 1] == 0
        # solvable system round-trip
        x0 = [rng.randint(-5, 5) for _ in range(n)]
        b = mat_vec(A, x0)
        x = s.solve(b)
        assert x is not None and mat_vec(A, x) == b
        # kernel really is the kernel
        for v in s.kernel_basis():
            assert all(c == 0 for c in mat_vec(A, v))
    return True


if __name__ == "__main__":
    print("[PASS] lib_family_dictionary_twin_intlinalg selftest" if _selftest() else "[FAIL] lib_family_dictionary_twin_intlinalg selftest")
