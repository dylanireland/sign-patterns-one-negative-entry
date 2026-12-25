"""Checks for the paper "Sign patterns with one negative entry outside the diagonal and eventual exponential positivity".

All decisions are exact (integers and fractions, Python 3.8 or later, no other packages). The matrices for patterns that violate condition (D) are
built with floating point numbers and then rounded to integers, and only the integer matrix is examined. The files orders45.json and matrices.json have
to be in the same folder. The last line is CONFIRMED, or the program stops with an error.

A sign pattern is a list of rows with the entries 1, -1, 0. EEP: all entries of exp(tA) are positive for all large t. A pattern requires EEP if every
real matrix with these signs is EEP."""
import itertools
import json
import math
import os
import random
import time
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))


# 1. The rightmost eigenvalues of an integer matrix

def charpoly(A):
    """the coefficients of det(zI - A) and the matrix coefficients of the adjugate of zI - A, leading ones first (Faddeev and Le Verrier)"""
    n = len(A); V = range(n); M = [[int(i == j) for j in V] for i in V]; c = [1]; adj = [M]
    for k in range(1, n+1):
        AM = [[sum(A[i][l]*M[l][j] for l in V) for j in V] for i in V]
        t = sum(AM[i][i] for i in V); assert t % k == 0
        c.append(-t//k); M = [[AM[i][j] + (c[k] if i == j else 0) for j in V] for i in V]; adj.append(M)
    assert not any(any(r) for r in adj.pop())                              # the theorem of Cayley and Hamilton
    return c, adj


def to_the_right(p, c):
    """number of zeros of p with real part > c by the scheme of Routh; None if a zero appears in its first column"""
    q = [Q(a) for a in p]
    for i in range(len(q)-1):
        for j in range(1, len(q)-i):
            q[j] += c*q[j-1]
    a, b = q[0::2], q[1::2]
    first = [a[0]]
    while b:
        if b[0] == 0:
            return None
        first.append(b[0]); r = a[0]/b[0]
        a, b = b, [a[i+1] - r*(b[i+1] if i+1 < len(b) else 0) for i in range(len(a)-1)]
    return sum(x*y < 0 for x, y in zip(first, first[1:]))


def value(q, x):
    v = Q(0)
    for a in q:
        v = v*x + a
    return v


def real_zeros(p, c):
    """number of different real zeros of p that are > c, by a Sturm chain; p(c) != 0"""
    n = len(p)-1
    chain = [[Q(a) for a in p], [Q(a*(n-i)) for i, a in enumerate(p[:-1])]]
    while True:
        a, b = chain[-2][:], chain[-1]
        while len(a) >= len(b):
            r = a[0]/b[0]
            a = [a[i] - r*(b[i] if i < len(b) else 0) for i in range(len(a))][1:]
        while a and a[0] == 0:
            a = a[1:]
        if not a:
            break
        chain.append([-x for x in a])
    changes = lambda s: sum(x*y < 0 for x, y in zip(s, s[1:]))
    return changes([v for v in (value(q, c) for q in chain) if v]) - changes([q[0] for q in chain])


def inverse_is_positive(A, c):
    n = len(A)
    M = [[(c if i == j else 0) - Q(A[i][j]) for j in range(n)] + [Q(i == j) for j in range(n)] for i in range(n)]
    for k in range(n):
        r = next((i for i in range(k, n) if M[i][k] != 0), None)
        if r is None:
            return False
        M[k], M[r] = M[r], M[k]
        d = M[k][k]; M[k] = [x/d for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                e = M[i][k]; M[i] = [x - e*y for x, y in zip(M[i], M[k])]
    return all(M[i][n+j] > 0 for i in range(n) for j in range(n))


def eigenvector_signs(adj, lo, hi):
    """the signs that certainly occur in the adjugate of hI - A for lo <= h <= hi. If h is a simple eigenvalue, the adjugate is a multiple of x y^T with the
    right and the left eigenvector x and y, so two different signs show that x and y are not both positive"""
    n = len(adj); top = max(abs(lo), abs(hi), 1); signs = set()
    for i in range(n):
        for j in range(n):
            q = [M[i][j] for M in adj]
            error = (hi-lo)*sum(abs(a)*(n-1-k)*top**(n-1-k) for k, a in enumerate(q)); v = value(q, lo)
            if abs(v) > error:
                signs.add(1 if v > 0 else -1)
    return signs


def decide(A, steps=100):
    """'nonreal': two or more eigenvalues have real part > c for some c, and no real eigenvalue is > c. So A is not EEP, by Lemma 2.1 (b).
    'EEP': only one eigenvalue h has real part > c for some c, so it is real, simple and strictly rightmost, and (dI - A)^(-1) > 0 for a number d > h. The
    Perron vectors of this inverse are the eigenvectors of A for h, because h is the real eigenvalue of A next to d. So A is EEP by Lemma 2.1 (a).
    'signs': there is an eigenvalue h as before, but it does not have two positive eigenvectors. So A is not EEP."""
    p, adj = charpoly(A)
    hi = Q(1 + max(sum(abs(x) for x in r) for r in A)); lo = -hi; one = False
    for k in range(steps):
        m = (lo+hi)/2; r = to_the_right(p, m)
        if r is None:
            m += (hi-lo)/977; r = to_the_right(p, m)
        assert r is not None
        if r == 0:
            hi = m
        else:
            lo = m
            if r == 1:
                one = True
            elif not one and real_zeros(p, m) == 0:
                return 'nonreal'
        if one and k % 8 == 7 and inverse_is_positive(A, hi):
            return 'EEP'
    assert one and eigenvector_signs(adj, lo, hi) == {1, -1}
    return 'signs'


# 2. The conditions, taken literally from the paper

def closure(D, a, inside=None):
    seen = {a}; todo = [a]
    while todo:
        x = todo.pop()
        for y in range(len(D)):
            if D[x][y] and y not in seen and (inside is None or y in inside):
                seen.add(y); todo.append(y)
    return seen


def arcs(S):
    n = len(S)
    return [[i != j and S[i][j] > 0 for j in range(n)] for i in range(n)]


def descents_are_short(D, starts, ends, allowed):
    """condition (D): all paths of all descents have at most two vertices. The first path begins in starts and ends in ends."""
    def paths(P):
        if P[-1] in ends:
            yield P
        for y in allowed:
            if D[P[-1]][y] and y not in P:
                yield from paths(P+[y])
    for a in starts:
        if a in allowed:
            for P in paths([a]):
                rest = allowed - set(P)
                if len(P) > 2 or not descents_are_short(D, {y for y in rest if any(D[x][y] for x in P)}, {y for y in rest if any(D[y][x] for x in P)}, rest):
                    return False
    return True


def main_conditions(S, s, t):
    """(A), (B), (C), (D) of Theorem 1.1 for a pattern whose only negative entry outside the diagonal is (s,t)"""
    n = len(S); V = range(n); D = arcs(S)
    a = all(len(closure(D, x)) == n for x in V) and [y for y in V if D[t][y]] == [s] and [x for x in V if D[x][s]] == [t]
    b = S[s][s] <= 0 and S[t][t] <= 0
    inner = [x for x in V if x not in (s, t)]; bound = {x for x in inner if S[x][x] < 0}
    return a, b, len(bound) < len(inner), descents_are_short(D, {x for x in bound if D[s][x]}, {x for x in bound if D[x][t]}, bound)


def pairs_and_nodes(S):
    """Lemma 2.3 (a) and the first half of (b) for several negative entries without common index: the mixed pairs (t,s) and the nodes; else None"""
    n = len(S); V = range(n); D = arcs(S)
    if any(len(closure(D, x)) < n for x in V):
        return None
    P = []
    for s in V:
        for t in V:
            if s != t and S[s][t] < 0:
                if [y for y in V if D[t][y]] != [s] or [x for x in V if D[x][s]] != [t] or S[s][s] > 0 or S[t][t] > 0:
                    return None
                P.append((t, s))
    if len({x for p in P for x in p}) < 2*len(P):
        return None
    return P, P + [(x,) for x in V if all(x not in p for p in P)]


def simple_cycles(D):
    def go(P):
        for y in range(P[0], len(D)):
            if D[P[-1]][y]:
                if y == P[0]:
                    yield P
                elif y not in P:
                    yield from go(P+[y])
    for a in range(len(D)):
        yield from go([a])


def separated_conditions(S):
    """(C'), (D'), (E') of Theorem 4.1, or None if its assumptions do not hold"""
    r = pairs_and_nodes(S)
    if r is None or not r[0]:
        return None
    P, N = r; D = arcs(S); k = len(N)
    E = [[a != b and D[N[a][-1]][N[b][0]] for b in range(k)] for a in range(k)]          # a pair node (t,s) is entered at t and left at s
    free = {a for a in range(k) if len(N[a]) == 1 and S[N[a][0]][N[a][0]] >= 0}; H = set(range(k)) - free
    cluster = [{b for b in closure(E, a, H) if a in closure(E, b, H)} for a in range(len(P))]
    if any(b < len(P) and b != a for a in range(len(P)) for b in cluster[a]):
        return None
    tame = all(descents_are_short(E, {b for b in C if E[a][b]}, {b for b in C if E[b][a]}, C - {a}) for a, C in enumerate(cluster))
    name = {b: a for a, C in enumerate(cluster) for b in C}; q = sorted({name.get(b, b) for b in range(k)}); at = {v: i for i, v in enumerate(q)}
    F = [[False]*len(q) for _ in q]
    for a in range(k):
        for b in range(k):
            x, y = at[name.get(a, a)], at[name.get(b, b)]
            if x != y and E[a][b]:
                F[x][y] = True
    good = all(sum(q[i] in free for i in Z) >= sum(q[i] < len(P) for i in Z) for Z in simple_cycles(F))
    return bool(free), tame, good


# 3. A matrix for a pattern that violates only (D): Sections 3 and 4.3

def solve(M, rhs):
    n = len(M); A = [list(map(complex, M[i])) + [complex(rhs[i])] for i in range(n)]
    for k in range(n):
        r = max(range(k, n), key=lambda i: abs(A[i][k])); A[k], A[r] = A[r], A[k]
        for i in range(n):
            if i != k and A[i][k]:
                f = A[i][k]/A[k][k]; A[i] = [x - f*y for x, y in zip(A[i], A[k])]
    return [A[i][n]/A[i][i] for i in range(n)]


def entry(N, V, a, b, w):
    """the entry (a,b) of (N + iwI)^(-1)"""
    V = sorted(V)
    return solve([[N.get((i, j), 0.0) + (1j*w if i == j else 0) for j in V] for i in V], [i == b for i in V])[V.index(a)]


TINY = 1e-10


def fill(N, V, D):
    for i in V:
        for j in V:
            if i != j and D[i][j]:
                N.setdefault((i, j), -TINY)


def long_path(V, D, P, b):
    if P[-1] == b:
        return P if len(P) > 2 else None
    for y in V:
        if D[P[-1]][y] and y not in P:
            r = long_path(V, D, P+[y], b)
            if r:
                return r
    return None


def bad_matrix(V, D, a, b):
    """N in M(D|V) such that the entry (a,b) of (N + iI)^(-1) has a positive imaginary part, by the proof of Lemma 3.1; None if there is none"""
    if a == b:
        R = V - {a}
        for j in R:
            for k in R:
                if D[a][j] and D[k][a] and k in closure(D, j, R):
                    N2 = bad_matrix(R, D, j, k)
                    if N2:
                        l = math.sqrt(3/entry(N2, R, j, k, 1).imag); N = dict(N2); N[a, j] = -l; N[k, a] = -l
                        N[a, a] = 0.05 + 1.0001*l*l*entry(N2, R, j, k, 0).real; fill(N, V, D)
                        return N
        return None
    P = long_path(V, D, [a], b)
    if P:
        d = 1/math.tan(5*math.pi/4/len(P)); N = {(i, i): d if i in P else 5.0 for i in V}
        for x, y in zip(P, P[1:]):
            N[x, y] = -1.0
        fill(N, V, D)
        return N
    R = V - {a, b}
    for j in R:
        for k in R:
            case = 1 if D[a][j] and D[k][a] else 2 if D[b][j] and D[k][b] else 3 if D[b][j] and D[k][a] else 0
            if not case or k not in closure(D, j, R):
                continue
            N2 = bad_matrix(R, D, j, k)
            if not N2:
                continue
            K = entry(N2, R, j, k, 1); g = entry(N2, R, j, k, 0).real; N = dict(N2); N[a, b] = -1.0
            if case < 3:
                x, o = (a, b) if case == 1 else (b, a); l = math.sqrt(3/K.imag)
                N[x, j] = -l; N[k, x] = -l; N[x, x] = 1 + l*l*g; N[o, o] = 5*(1 + l*l*g + l*l*abs(K))
            else:
                v = 8*g/K.imag; l = v/math.sqrt(2*g); N[b, j] = -l; N[k, a] = -l; N[a, a] = N[b, b] = v
            fill(N, V, D)
            return N
    return None


def matrix_against_D(S):
    """an integer matrix with the pattern S whose rightmost eigenvalues are not real; s = 0, t = n-1"""
    n = len(S); t = n-1; D = arcs(S); inner = range(1, t); B = {i for i in inner if S[i][i] < 0}
    for a in B:
        for b in B:
            if not (D[0][a] and D[b][t] and b in closure(D, a, B)):
                continue
            N = bad_matrix(B, D, a, b)
            if not N:
                continue
            G = entry(N, B, a, b, 1); g = entry(N, B, a, b, 0).real
            assert G.imag > 0
            for e in range(2, 15):
                x = 10.0**(-e/2); bb = 2*x/G.imag; c = G.real + (1-x*x)/bb
                if x >= min(N[i, i] for i in B) or c <= 0 or 1 - bb*(g - G.real) <= 0.05:
                    continue
                A = [[0.0]*n for _ in range(n)]
                for i in B:
                    for j in B:
                        A[i][j] = (x if i == j else 0) - N.get((i, j), 0.0)
                A[0][a] = 1.0; A[b][t] = 1.0; A[t][0] = bb; A[0][t] = -c
                for small in (x*1e-4, x*1e-6, x*1e-8):
                    Z = [[int(round((A[i][j] if abs(A[i][j]) > small else small*S[i][j])*10**20)) for j in range(n)] for i in range(n)]
                    if [[(v > 0)-(v < 0) for v in r] for r in Z] == S and decide(Z, 260) == 'nonreal':
                        return Z
    return None


# 4. Random patterns and matrices

def random_matrix(S, rnd):
    e = rnd.choice((2, 6, 12, 18))
    return [[v and v*max(1, int(2**rnd.uniform(0, e))) for v in r] for r in S]


def random_one(n, rnd):
    """a random pattern with the negative entry (0,n-1) that has a chance to satisfy (A)"""
    d = rnd.choice((0.25, 0.35, 0.5, 0.7)); pb = rnd.choice((0.3, 0.6, 0.85)); t = n-1
    S = [[0]*n for _ in range(n)]; S[0][t] = -1; S[t][0] = 1; S[0][0] = rnd.choice((0, -1)); S[t][t] = rnd.choice((0, -1))
    for i in range(1, t):
        S[i][i] = -1 if rnd.random() < pb else rnd.choice((0, 0, 1)); S[0][i] = int(rnd.random() < d); S[i][t] = int(rnd.random() < d)
        for j in range(1, t):
            if i != j:
                S[i][j] = int(rnd.random() < d)
    return S


def random_pairs(n, k, rnd):
    """a random pattern with k disjoint mixed pairs"""
    v = list(range(n)); rnd.shuffle(v); d = rnd.choice((0.2, 0.3, 0.45)); N = [(v[2*i], v[2*i+1]) for i in range(k)] + [(x,) for x in v[2*k:]]
    S = [[0]*n for _ in range(n)]
    for K in N:
        for x in K:
            S[x][x] = rnd.choice((0, 0, -1)) if len(K) == 2 else rnd.choice((0, 1, -1, -1))
        if len(K) == 2:
            S[K[0]][K[1]] = 1; S[K[1]][K[0]] = -1
        for M in N:
            if M != K and rnd.random() < d:
                S[K[-1]][M[0]] = 1
    return S


def canonical(S):
    n = len(S)
    return min(''.join('0+-'[S[p[i]][p[j]]] for i in range(n) for j in range(n) if i != j) for p in itertools.permutations(range(n)))


# 5. The lists of orders 4 and 5

def one_negative(n):
    """all patterns without diagonal with the negative entry (0,n-1) that satisfy (A)"""
    t = n-1; inner = range(1, t); places = [(0, i) for i in inner] + [(i, t) for i in inner] + [(i, j) for i in inner for j in inner if i != j]
    for bits in itertools.product((0, 1), repeat=len(places)):
        S = [[0]*n for _ in range(n)]; S[0][t] = -1; S[t][0] = 1
        for (i, j), v in zip(places, bits):
            S[i][j] = v
        if main_conditions(S, 0, t)[0]:
            yield S


def with_paths(sizes):
    """all patterns without diagonal that satisfy Lemma 2.3 (a) for all negative entries and whose special arcs form paths with the given numbers of vertices"""
    n = sum(sizes); start = [sum(sizes[:k]) for k in range(len(sizes))]; end = [a+m-1 for a, m in zip(start, sizes)]
    places = [(e, a) for k, e in enumerate(end) for l, a in enumerate(start) if k != l or sizes[k] > 2]
    for bits in itertools.product((0, 1), repeat=len(places)):
        S = [[0]*n for _ in range(n)]
        for a, e in zip(start, end):
            for i in range(a, e):
                S[i][i+1] = 1; S[i+1][i] = -1
        for (i, j), v in zip(places, bits):
            S[i][j] = v
        if all(len(closure(arcs(S), x)) == n for x in range(n)):
            yield S


def two_pairs_5():
    """the patterns for Theorem 5.2 (1)"""
    return (S for S in with_paths((2, 2, 1)) if all(len(Z) < 5 for Z in simple_cycles(arcs(S))))


def common_index(n):
    """the patterns for Theorem 5.2 (2)"""
    return with_paths((3,) + (1,)*(n-3))


def theorem_52(S, sizes):
    if sizes == (2, 2, 1):
        return S[4][4] >= 0 and all(len(Z) < 5 for Z in simple_cycles(arcs(S)))
    return sizes[0] == 3 and max(sizes[1:]) == 1 and (any(S[j][j] >= 0 for j in range(3, len(S))) or S[0][0] == S[2][2] == 0)


def matrix_for_52(S, sizes):
    """the matrix A_0 in the proof of Theorem 5.2 or, for (2,2,1) without a cycle of length 5, in the first paragraph of Section 4.3; its zeros are then replaced by small numbers"""
    n = len(S); A = [[0]*n for _ in range(n)]
    special = [(i, j) for i in range(n) for j in range(n) if i != j and S[i][j] > 0 > S[j][i]]
    long = [Z for Z in simple_cycles(arcs(S)) if len(Z) == n]
    if long and sizes not in ((3, 1), (3, 1, 1)):
        Z = [(x, y) for x, y in zip(long[0], long[0][1:]+long[0][:1])]
        a, b = next((a, b) for a in special for b in special if a in Z and b in Z and not set(a) & set(b))
        for i, j in Z:
            A[i][j] = 2
        if n == 4:
            i, j = next(x for x in Z if x not in (a, b)); A[i][j] = 1
        A[a[1]][a[0]] = -2 if n == 4 else -18; A[b[1]][b[0]] = -2 if n == 4 else -20
    elif sizes == (2, 2, 1):
        A[0][1] = A[2][3] = 1; A[1][0] = A[3][2] = A[4][4] = -1
    else:
        for j in range(3, n):
            A[j][j] = -1
        k, i, j = (0, 1, 2) if S[0][0] < 0 else (2, 0, 1)
        A[k][k] = A[j][i] = -1; A[i][j] = 1
    A = [[1000000*A[i][j] or S[i][j] for j in range(n)] for i in range(n)]
    assert [[(v > 0)-(v < 0) for v in r] for r in A] == S
    return A


def main():
    start = time.time(); rnd = random.Random(20261224); f = math.factorial
    say = lambda text: print('%5.1f s  %s' % (time.time()-start, text), flush=True)
    data = json.load(open(os.path.join(HERE, 'orders45.json'))); bad = json.load(open(os.path.join(HERE, 'matrices.json')))

    for name, A, want in bad['paper']:
        assert decide(A, 200) == want, name
        S = [[(v > 0)-(v < 0) for v in r] for r in A]
        if name[0] in 'bcde':
            c = main_conditions(S, 0, len(S)-1); assert [i for i in range(4) if not c[i]] == ['bcde'.index(name[0])], name
        if name == 'separated':
            assert separated_conditions(S) == (True, True, False) and all(decide(random_matrix(S, rnd)) == 'EEP' for _ in range(300))
    S = [[0, 1, 1, -1], [0, -1, 0, 1], [0, 0, 0, 1], [1, 0, 0, 0]]
    assert all(main_conditions(S, 0, 3)) and all(decide(random_matrix(S, rnd)) == 'EEP' for _ in range(20))
    say('the matrices in Sections 1.2 and 4 and in the proof of Theorem 5.2 are not EEP. 300 random matrices for example (2) in Section 4 are EEP')

    for n, want in ((3, 48), (4, 6912), (5, 3340480)):
        L = list(one_negative(n)); assert len(L)*n*(n-1)*4*(3**(n-2)-1) == want
        if n > 3:
            assert sorted({canonical(S) for S in L}) == data['one'][str(n)]
    say('one negative entry: %d, %d and %d patterns of order 3, 4 and 5 satisfy (A), (B) and (C)' % (48, 6912, 3340480))

    number = {}; yes = no = 0; lists = {}
    for sizes, places in (((4,), f(4)), ((3, 1), f(4)), ((2, 2), f(4)//2), ((5,), f(5)), ((4, 1), f(5)), ((3, 2), f(5)), ((3, 1, 1), f(5)//2), ((2, 2, 1), f(5)//2)):
        n = sum(sizes); path = [m > 1 for m in sizes for _ in range(m)]; total = 0
        for S in with_paths(sizes):
            for diag in itertools.product(*[(0, -1) if b else (0, 1, -1) for b in path]):
                for i, v in enumerate(diag):
                    S[i][i] = v
                if theorem_52(S, sizes):
                    total += places; lists.setdefault(sizes, set()).add(canonical(S))
                    if sizes != (3, 1, 1) or tuple(map(tuple, S)) <= tuple(tuple(S[i][j] for j in (0, 1, 2, 4, 3)) for i in (0, 1, 2, 4, 3)):
                        yes += 3; assert all(decide(random_matrix(S, rnd)) == 'EEP' for _ in range(3)), S
                else:
                    no += 1; assert decide(matrix_for_52(S, sizes)) == 'nonreal', S
        number[sizes] = total
    assert {k: v for k, v in number.items() if v} == {(3, 1): 864, (3, 1, 1): 142560, (2, 2, 1): 5760}
    assert sorted(lists[3, 1]) == data['common']['4'] and sorted(lists[3, 1, 1]) == data['common']['5'] and sorted(lists[2, 2, 1]) == data['pairs']['5']
    say('Theorem 5.2: 864 patterns of order 4 and 5760 + 142560 of order 5. %d random matrices for them are EEP. For each of the %d other patterns with\n'
        '         at least two negative entries that satisfy the conditions on D, S_ss and S_tt (up to permutations) the matrix in the proof is not EEP' % (yes, no))

    good = 0
    for n in (3, 4, 5, 6, 7):
        k = 0
        while k < 40:
            S = random_one(n, rnd)
            if all(main_conditions(S, 0, n-1)):
                k += 1; good += 3; assert all(decide(random_matrix(S, rnd)) == 'EEP' for _ in range(3)), S
    say('Theorem 1.1: %d random matrices of order 3 to 7 for patterns that satisfy (A) to (D), all are EEP' % good)
    count = 0
    for n, num, deep in ((6, 30, False), (7, 15, False), (8, 8, True)):
        k = 0
        while k < num:
            S = random_one(n, rnd); c = main_conditions(S, 0, n-1)
            if not all(c[:3]) or c[3]:
                continue
            D = arcs(S); B = {i for i in range(1, n-1) if S[i][i] < 0}
            if deep and any(long_path(B, D, [a], b) for a in B for b in B if D[0][a] and D[b][n-1]):
                continue
            k += 1; count += 1; assert matrix_against_D(S), S
    say('Theorem 1.1: %d random patterns of order 6 to 8 that violate only (D), and for each of them a matrix that is not EEP' % count)
    for name, A, want in bad['random']:
        S = [[(v > 0)-(v < 0) for v in r] for r in A]
        assert main_conditions(S, 0, len(S)-1) == (True, True, True, False) and decide(A, 260) == want == 'nonreal', name

    k = 0
    while k < 100:
        S = random_pairs(rnd.choice((6, 7, 8)), 2, rnd); r = separated_conditions(S)
        if r and all(r):
            k += 1; assert all(decide(random_matrix(S, rnd)) == 'EEP' for _ in range(2)), S
    say('Theorem 4.1: 200 random matrices of order 6 to 8 for patterns with two mixed pairs that satisfy the conditions, all are EEP')
    print('CONFIRMED')


if __name__ == '__main__':
    main()
