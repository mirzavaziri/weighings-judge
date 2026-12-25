#!/usr/bin/env python3
"""Checks for the paper "How many weighings does it take to convince a judge?"
(M. Mirzavaziri and D. Yaqubi), https://mirzavaziri.arith.land/papers/weighings-judge/

Every computational claim of the paper is recomputed and compared with the value the
paper states; each line of the output says PASS or FAIL.  Standard library only.

Model (Section 2 of the paper).  There are r genuine (light) and s counterfeit (heavy)
coins; with k weighings every coin has a type v in {-1,0,1}^k (+ pan, other pan, off).
A design is a dict  type -> (number of genuine coins, number of counterfeit coins).
A hypothesis is an s-set S of coins; it is consistent when every weighing would show the
same outcome had S been the counterfeit set.  A design is a proof when the pans hold
equally many coins in every weighing and the true set is the only consistent hypothesis.
"""
import itertools, sys, time
from fractions import Fraction
from math import comb

T0 = time.time()
RESULTS = []


def check(name, computed, expected):
    ok = computed == expected
    RESULTS.append(ok)
    print('%s  %s: computed %s, paper %s' % ('PASS' if ok else 'FAIL', name, computed, expected), flush=True)


def section(title):
    print('\n== %s' % title, flush=True)


# ---------------------------------------------------------------- the judge

def margins(design, k):
    """K_j = sigma_j(F): counterfeit coins on the + pan minus those on the other pan."""
    return [sum(f * t[j] for t, (g, f) in design.items()) for j in range(k)]


def pans_equal(design, k):
    return all(sum((g + f) * t[j] for t, (g, f) in design.items()) == 0 for j in range(k))


def consistent_count(design, k):
    """Exact number of consistent hypotheses (the true one included).  A hypothesis is
    described by how many coins of each type it calls counterfeit, and weighted by the
    number of ways to choose those coins (a product of binomials)."""
    K = margins(design, k)
    nf = sum(f for g, f in design.values())
    items = [(t, g + f) for t, (g, f) in design.items() if g + f]
    m = len(items)
    rmax = [[0] * k for _ in range(m + 1)]
    rmin = [[0] * k for _ in range(m + 1)]
    rN = [0] * (m + 1)
    for i in range(m - 1, -1, -1):
        t, N = items[i]
        rN[i] = rN[i + 1] + N
        for j in range(k):
            v = N * t[j]
            rmax[i][j] = rmax[i + 1][j] + max(v, 0)
            rmin[i][j] = rmin[i + 1][j] + min(v, 0)

    def alive(i, cnt, s):
        if cnt + rN[i] < nf:
            return False
        for j in range(k):
            lo, hi = s[j] + rmin[i][j], s[j] + rmax[i][j]
            if (K[j] > 0 and hi < 1) or (K[j] < 0 and lo > -1) or (K[j] == 0 and (lo > 0 or hi < 0)):
                return False
        return True

    states = {(0,) * (k + 1): 1}
    for i, (t, N) in enumerate(items):
        new = {}
        for st, w in states.items():
            for x in range(min(N, nf - st[0]) + 1):
                key = (st[0] + x,) + tuple(st[1 + j] + x * t[j] for j in range(k))
                if alive(i + 1, key[0], key[1:]):
                    new[key] = new.get(key, 0) + w * comb(N, x)
        states = new
    return sum(states.values())


def is_proof(design, k):
    return pans_equal(design, k) and consistent_count(design, k) == 1


def mirror_count(U, c, K):
    """Exact number of consistent hypotheses for a design with c[i] genuine coins of type
    U[i] and c[i] counterfeit coins of type -U[i] (Section 4).  Exchanging alpha_i genuine
    and beta_i counterfeit coins of the i-th pair of groups changes the outcome vector by
    sum (alpha_i + beta_i) U[i], so the search runs over eps = alpha + beta."""
    m, k = len(U), len(K)
    cap = [2 * x for x in c]
    rmax = [[0] * k for _ in range(m + 1)]
    rmin = [[0] * k for _ in range(m + 1)]
    for i in range(m - 1, -1, -1):
        for j in range(k):
            v = cap[i] * U[i][j]
            rmax[i][j] = rmax[i + 1][j] + max(v, 0)
            rmin[i][j] = rmin[i + 1][j] + min(v, 0)
    eps = [0] * m
    total = 0

    def weight():
        s = sum(eps)
        if s % 2:
            return 0
        poly = {0: 1}
        for i in range(m):
            new = {}
            for a in range(max(0, eps[i] - c[i]), min(c[i], eps[i]) + 1):
                w = comb(c[i], a) * comb(c[i], eps[i] - a)
                for d, v in poly.items():
                    new[d + a] = new.get(d + a, 0) + v * w
            poly = new
        return poly.get(s // 2, 0)

    def rec(i, D):
        nonlocal total
        for j in range(k):
            lo, hi = K[j] + D[j] + rmin[i][j], K[j] + D[j] + rmax[i][j]
            if (K[j] > 0 and hi < 1) or (K[j] == 0 and (lo > 0 or hi < 0)) or (K[j] < 0 and lo > -1):
                return
        if i == m:
            total += weight()
            return
        for e in range(cap[i] + 1):
            eps[i] = e
            rec(i + 1, [D[j] + e * U[i][j] for j in range(k)])
        eps[i] = 0

    rec(0, [0] * k)
    return total


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for x in range(total, -1, -1):
        for rest in compositions(total - x, parts - 1):
            yield (x,) + rest


def search(r, s, k):
    """Exhaustive search over all placements of r genuine and s counterfeit coins in k
    weighings; returns a proof or None.  Two exact reductions: the pans of a weighing may be
    exchanged, so K_j >= 0; and every genuine type must kill the single swap with every
    counterfeit type present (Section 2), otherwise that swap is a consistent exchange."""
    types = list(itertools.product((1, 0, -1), repeat=k))
    n_t = len(types)
    for f in compositions(s, n_t):
        K = [sum(f[i] * types[i][j] for i in range(n_t)) for j in range(k)]
        if min(K) < 0:
            continue
        supp = [types[i] for i in range(n_t) if f[i]]
        allowed = [x for i, x in enumerate(types) if not f[i] and all(
            any((K[j] > 0 and y[j] - x[j] >= K[j]) or (K[j] == 0 and x[j] != y[j]) for j in range(k)) for y in supp)]
        if not allowed:
            continue
        for g in compositions(r, len(allowed)):
            if any(sum(g[a] * allowed[a][j] for a in range(len(allowed))) != -K[j] for j in range(k)):
                continue
            design = {types[i]: (0, f[i]) for i in range(n_t) if f[i]}
            for a, x in enumerate(allowed):
                if g[a]:
                    design[x] = (g[a], 0)
            if consistent_count(design, k) == 1:
                return design
    return None


def halving(n, k):
    """The halving strategy of Proposition 3.2 (None if it does not reach n pairs)."""
    G = [[0] * k for _ in range(n)]
    F = [[0] * k for _ in range(n)]
    m = 0
    for j in range(k):
        if m >= n:
            break
        if j < k - 1:
            p = min(m + 1, n - m); mp = p - 1
        else:
            p = n - m; mp = 0 if p == 1 else p - 2
            if mp > m:
                return None
        for i in range(mp):            # certified genuine on the + pan, certified counterfeit opposite
            G[i][j], F[i][j] = 1, -1
        for i in range(m, m + p):      # new counterfeit on the + pan, new genuine opposite
            F[i][j], G[i][j] = 1, -1
        m += p
    if m < n:
        return None
    return groups([(tuple(v), 1) for v in G], [(tuple(v), 1) for v in F])


def open_halving(r, s, k):
    """Proposition 6.1(2): the open steps of Proposition 3.2 (p = m+1 new pairs against m
    certified ones) until all r genuine coins are certified; the other coins stay off."""
    G = [[0] * k for _ in range(r)]
    F = [[0] * k for _ in range(s)]
    m = 0
    for j in range(k):
        if m >= r:
            break
        p = min(m + 1, r - m)
        for i in range(p - 1):
            G[i][j], F[i][j] = 1, -1
        for i in range(m, m + p):
            F[i][j], G[i][j] = 1, -1
        m += p
    if m < r:
        return None
    return groups([(tuple(v), 1) for v in G], [(tuple(v), 1) for v in F])


def groups(gen, fake):
    d = {}
    for t, c in gen:
        g, f = d.get(t, (0, 0)); d[t] = (g + c, f)
    for t, c in fake:
        g, f = d.get(t, (0, 0)); d[t] = (g, f + c)
    return d


# ---------------------------------------------------------------- matrices

def inverse_neg(M):
    """det(M) and -M^{-1} by exact rational elimination (None if singular)."""
    k = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(k)] for i, row in enumerate(M)]
    det = Fraction(1)
    for c in range(k):
        r = next((r for r in range(c, k) if A[r][c] != 0), None)
        if r is None:
            return 0, None
        if r != c:
            A[c], A[r] = A[r], A[c]; det = -det
        det *= A[c][c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r2 in range(k):
            if r2 != c and A[r2][c] != 0:
                fct = A[r2][c]
                A[r2] = [x - fct * y for x, y in zip(A[r2], A[c])]
    P = [[-A[i][k + j] for j in range(k)] for i in range(k)]
    if all(x.denominator == 1 for row in P for x in row):
        P = [[int(x) for x in row] for row in P]
    return det, P


def admissible(M):
    """Hypotheses of Theorem 4.1: entries in {-1,0,1}, det = +-1, P = -M^{-1} >= 0.
    Returns P, or None."""
    if any(x not in (-1, 0, 1) for row in M for x in row):
        return None
    det, P = inverse_neg(M)
    if P is None or abs(det) != 1 or any(x < 0 for row in P for x in row):
        return None
    return P


def det_int(M):
    k = len(M)
    if k == 1:
        return M[0][0]
    if k == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    if k == 3:
        a, b, c = M
        return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])
    return sum((-1) ** j * M[0][j] * det_int([row[:j] + row[j + 1:] for row in M[1:]]) for j in range(k) if M[0][j])


def admissible_fast(M):
    """Same as admissible() for small k by integer cofactors (det = +-1, so P = -det adj M)."""
    k = len(M)
    d = det_int(M)
    if d not in (1, -1):
        return None
    if k == 1:
        return [[-d]] if -d >= 0 else None
    P = [[0] * k for _ in range(k)]
    for i in range(k):
        rest = [M[x] for x in range(k) if x != i]
        for j in range(k):
            v = -d * (-1) ** (i + j) * det_int([[r[c] for c in range(k) if c != j] for r in rest])
            if v < 0:
                return None
            P[j][i] = v
    return P


def max_entry_sum(k):
    """Exhaustive maximum of the entry sum of P over all admissible k x k matrices.  Permuting
    the rows of M permutes the columns of M^{-1}, so sets of k distinct rows suffice."""
    rows = [list(r) for r in itertools.product((-1, 0, 1), repeat=k)]
    best = 0
    for combo in itertools.combinations(rows, k):
        P = admissible_fast(list(combo))
        if P is not None:
            best = max(best, sum(map(sum, P)))
    return best


def matrix_design(M, P):
    """Theorem 4.1: c_i = (P 1)_i genuine coins of type u_i (column i of M) and c_i
    counterfeit coins of type -u_i."""
    k = len(M)
    return [tuple(M[j][i] for j in range(k)) for i in range(k)], [sum(row) for row in P]


def border(M, P, a, b):
    """Lemma 4.2: the bordered matrix M' and the claimed -M'^{-1}."""
    k = len(M)
    p = [sum(P[i][j] * a[j] for j in range(k)) for i in range(k)]
    q = [sum(b[i] * P[i][j] for i in range(k)) for j in range(k)]
    bPa = sum(b[i] * p[i] for i in range(k))
    M2 = [list(M[i]) + [a[i]] for i in range(k)] + [list(b) + [-1 - bPa]]
    P2 = [[P[i][j] + p[i] * q[j] for j in range(k)] + [p[i]] for i in range(k)] + [q + [1]]
    return M2, P2, p, q, bPa


# ============================================================================ checks

if __name__ == '__main__':
    from witnesses import WITNESS, W812

    section('Proposition 3.1 and Proposition 6.1(1): one weighing')
    one = {(r, s): search(r, s, 1) is not None for r in range(1, 9) for s in range(r, 9)}
    check('w(n) = 1 exactly for n <= 2 (n = 1..8)', [n for n in range(1, 9) if one[n, n]], [1, 2])
    check('w(r,s) = 1 iff r = 1 or r = s = 2 (1 <= r <= s <= 8)',
          sorted(rs for rs, v in one.items() if v), sorted([(1, s) for s in range(1, 9)] + [(2, 2)]))

    section('Theorem 3.3 and Section 6: two weighings, exhaustive search over the nine types')
    t = time.time()
    two = {(r, s): search(r, s, 2) is not None for r in range(1, 9) for s in range(r, 9)}
    print('      (search for 1 <= r <= s <= 8: %.1f s)' % (time.time() - t))
    check('w(n) = 2 exactly for n in {3,4}; no two-weighing proof for n = 5..8',
          [n for n in range(3, 9) if two[n, n] and not one[n, n]], [3, 4])
    check('w(r,s) = 2 for r in {2,3} and r <= s <= 8, (r,s) != (2,2)',
          all(two[r, s] and not one[r, s] for r in (2, 3) for s in range(r, 9) if (r, s) != (2, 2)), True)
    check('w(4,4) = 2', two[4, 4] and not one[4, 4], True)
    check('pairs (r,s) with r >= 5 or r = 4 < s (s <= 8) that two weighings certify',
          sorted(rs for rs, v in two.items() if v and (rs[0] >= 5 or (rs[0] == 4 and rs[1] > 4))), [])
    check('w(4,5) = 3: the open halving steps of Proposition 6.1(2) certify 4+5 with three weighings',
          is_proof(open_halving(4, 5, 3), 3), True)

    section('Proposition 3.2: the halving strategy')
    bad = [(n, k) for k in range(1, 6) for n in range(1, 2 ** k + 1) if halving(n, k) is None or not is_proof(halving(n, k), k)]
    check('halving designs are proofs for every n <= 2^k, k <= 5', bad, [])
    check('w(n) = 3 for 5 <= n <= 8', all(is_proof(halving(n, 3), 3) and not two[n, n] for n in range(5, 9)), True)
    check('the corollary: seven against seven needs exactly three weighings', (two[7, 7], is_proof(halving(7, 3), 3)), (False, True))

    section('Table 1: twelve pairs with three weighings')
    A, B, C = (1, -1, 0), (0, 1, -1), (-1, -1, 1)
    D, E, H = (1, 1, -1), (0, -1, 1), (-1, 1, 0)
    typ = {'A': A, 'B': B, 'C': C, 'D': D, 'E': E, 'H': H}
    size = {'A': 3, 'B': 5, 'C': 4, 'D': 4, 'E': 5, 'H': 3}
    t12 = groups([(typ[x], size[x]) for x in 'ABC'], [(typ[x], size[x]) for x in 'DEH'])
    cap = [('AD', 'CH'), ('BDH', 'ACE'), ('CE', 'BD')]   # the caption: + pan against the other pan
    check('the caption describes the table',
          all({x for x in typ if typ[x][j] == 1} == set(cap[j][0]) and {x for x in typ if typ[x][j] == -1} == set(cap[j][1]) for j in range(3)), True)
    check('pans hold equally many coins', pans_equal(t12, 3), True)
    check('margins (+ pan heavier every time; one margin 2, Section 4)', margins(t12, 3), [1, 2, 1])
    check('H = -A, E = -B, D = -C with equal sizes',
          all(typ[y] == tuple(-v for v in typ[x]) and size[x] == size[y] for x, y in (('A', 'H'), ('B', 'E'), ('C', 'D'))), True)
    check('every coin takes part in at least two weighings', min(sum(v != 0 for v in t) for t in t12), 2)
    check('consistent hypotheses among all C(24,12) (exact count)', consistent_count(t12, 3), 1)

    section('Section 4: thirty-two pairs with four weighings')
    g32 = [((1, -1, -1, 1), 4), ((0, 1, -1, 0), 13), ((0, -1, 1, -1), 10), ((-1, 0, 1, 1), 5)]
    d32 = groups(g32, [(tuple(-v for v in u), c) for u, c in g32])
    K32 = margins(d32, 4)
    check('pans equal; number of pairs', (pans_equal(d32, 4), sum(c for _, c in g32)), (True, 32))
    check('one margin is 2, the others 1', sorted(K32), [1, 1, 1, 2])
    check('consistent hypotheses (exact count)', consistent_count(d32, 4), 1)
    check('the same by the exchange count', mirror_count([u for u, _ in g32], [c for _, c in g32], K32), 1)

    section('Theorem 4.1 and its examples')
    check('k = 1: M = (-1) gives one pair', sum(map(sum, admissible([[-1]]))), 1)
    check('k = 2: M = ((-1,1),(0,-1)) gives three pairs', sum(map(sum, admissible([[-1, 1], [0, -1]]))), 3)
    fails, n_adm = [], 0
    for k in (1, 2, 3):
        rows = list(itertools.product((-1, 0, 1), repeat=k))
        for Mt in itertools.product(rows, repeat=k):
            M = [list(r) for r in Mt]
            P = admissible_fast(M)
            if P is None:
                continue
            n_adm += 1
            U, c = matrix_design(M, P)
            d = groups([(u, x) for u, x in zip(U, c) if x], [(tuple(-v for v in u), x) for u, x in zip(U, c) if x])
            if not (pans_equal(d, k) and margins(d, k) == [1] * k and consistent_count(d, k) == 1):
                fails.append(M)
    print('      (%d admissible matrices with k <= 3)' % n_adm)
    check('every admissible matrix with k <= 3 gives a proof with all margins 1', fails, [])
    ok_h = []
    for k in range(1, 11):
        P = [[(1 if i == j else 2 ** (i - j - 1) if i > j else 0) for j in range(k)] for i in range(k)]
        M = inverse_neg(P)[1]                                   # M = -P^{-1}, so -M^{-1} = P
        ok_h.append(admissible(M) == P and sum(map(sum, P)) == 2 ** k - 1)
    check('halving matrices: -M^{-1} lower triangular with entries 2^(i-j-1), M a sign matrix, sum 2^k - 1 (k <= 10)', all(ok_h), True)
    M5 = [[-1, -1, 1, 1, 0], [-1, 1, 0, 0, 1], [1, -1, -1, 0, 1], [0, 1, 1, -1, -1], [-1, 1, -1, 1, -1]]
    P5 = [[4, 2, 8, 7, 3], [3, 1, 6, 5, 2], [2, 1, 5, 4, 2], [4, 2, 9, 8, 3], [1, 0, 2, 2, 1]]
    det5, Q5 = inverse_neg(M5)
    check('5 x 5 example: |det M| and -M^{-1} as printed', (int(abs(det5)), Q5), (1, P5))
    check('5 x 5 example: entry sum', sum(map(sum, P5)), 87)
    U5, c5 = matrix_design(M5, P5)
    check('5 x 5 example: the 87-pair design is a proof (exact exchange count)', mirror_count(U5, c5, [1] * 5), 1)

    section('Lemma 4.2: bordering')
    bad = tested = 0
    for M in ([[-1]], [[-1, 1], [0, -1]], [[-1, 0, 1], [1, -1, -1], [0, 1, -1]], M5):
        P = admissible(M)
        k = len(M)
        for a in itertools.product((-1, 0, 1), repeat=k):
            for b in itertools.product((-1, 0, 1), repeat=k):
                M2, P2, p, q, bPa = border(M, P, a, b)
                if min(p) < 0 or min(q) < 0 or bPa not in (0, -1, -2):
                    continue
                tested += 1
                if admissible(M2) != P2 or sum(map(sum, P2)) != sum(map(sum, P)) + (sum(p) + 1) * (sum(q) + 1):
                    bad += 1
    print('      (%d admissible borderings of four base matrices)' % tested)
    check("bordered matrices: sign matrix, |det| = 1, -M'^{-1} as stated, sum S + (x+1)(y+1)", bad, 0)

    section('Table 2: S(k) and the lower bounds for f(k)')
    t = time.time()
    exact = [max_entry_sum(k) for k in (1, 2, 3, 4)]
    print('      (exhaustive search over admissible matrices, k <= 4: %.1f s)' % (time.time() - t))
    check('S(k) for k <= 4 (exhaustive, so exact)', exact, [1, 3, 9, 27])
    claimed = {5: 87, 6: 347, 7: 1345, 8: 5393, 9: 21470}
    W = dict(WITNESS); W[5] = M5
    for k in range(5, 10):
        if k not in W:
            print('NOTE  S(%d) >= %d: no witness matrix reproduced by our beam search (not counted)' % (k, claimed[k]))
            continue
        P = admissible(W[k])
        check('S(%d) >= %d: entry sum of an admissible %d x %d witness' % (k, claimed[k], k, k), sum(map(sum, P)) if P else None, claimed[k])
    check('f(1..4) >= 2, 4, 12, 32 (halving, halving, Table 1, the 32-pair design)',
          [is_proof(halving(2, 1), 1), is_proof(halving(4, 2), 2), is_proof(t12, 3), is_proof(d32, 4)], [True] * 4)
    check('f(1) = 2 and f(2) = 4 exact (with Theorem 3.3; searched up to n = 8)',
          (max(n for n in range(1, 9) if one[n, n]), max(n for n in range(1, 9) if two[n, n])), (2, 4))

    section('Problem 7.2: w(n) = 3 for 5 <= n <= 10 and n = 12')
    M3 = [[-1, 0, 1], [1, -1, -1], [0, 1, -1]]
    U3, c3 = matrix_design(M3, admissible(M3))
    check('n = 9: a 3 x 3 matrix with entry sum 9 gives a proof', (sum(c3), mirror_count(U3, c3, [1, 1, 1])), (9, 1))
    d10 = groups([(A, 3), (B, 4), (C, 3)], [(D, 3), (E, 4), (H, 3)])
    check('n = 10: the Table 1 groups with sizes 3,4,3 and 3,4,3 give a proof', is_proof(d10, 3), True)
    check('n = 5..10 and 12 cannot be done with two weighings (Theorem 3.3; searched for n <= 8)',
          [n for n in range(5, 9) if two[n, n]], [])

    section('Section 6: w(8,12) <= 3')
    if W812 is None:
        print('NOTE  w(8,12) <= 3: no three-weighing proof reproduced by our search (not counted)')
    else:
        d = {tuple(t): tuple(v) for t, v in W812}
        check('a three-weighing proof for 8 genuine and 12 counterfeit coins',
              (sum(g for g, f in d.values()), sum(f for g, f in d.values()), is_proof(d, 3)), (8, 12, True))
    check('Proposition 6.1(2) gives only ceil(log2(8+1))', (8).bit_length(), 4)

    n_pass = sum(RESULTS)
    print('\n%d checks, %d passed, %d failed, %.0f s' % (len(RESULTS), n_pass, len(RESULTS) - n_pass, time.time() - T0))
    sys.exit(0 if n_pass == len(RESULTS) else 1)
