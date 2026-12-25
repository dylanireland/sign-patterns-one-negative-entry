#!/usr/bin/env python3
"""A second check of the paper

    Sign patterns with one negative entry outside the diagonal and eventual exponential positivity

It shares no code with verify.py and works in another way. It computes exp(tA) itself, for times t up to 2^40, with whole numbers of about 600 binary
digits and a lower and an upper bound for every entry (interval arithmetic). So a sign that it reports is certain for the time t in question. That a matrix is
EEP (all entries of exp(tA) are positive for all large t) is shown by two consecutive powers of A + aI. The condition (D) is tested by the recursion (3.1).
Python 3.8 or later, no other packages. Run it with  python3 second_check.py . The last line is CONFIRMED, or the program stops with an error. The files
orders45.json and matrices.json have to be in the same folder.
"""
import itertools
import json
import os
import random
import time

BITS = 600
FACTORIAL = 1
for _k in range(1, 101):
    FACTORIAL *= _k


# A matrix with bounds is a list of rows of pairs (low, high). Only the signs matter, so a common positive factor is free.

def times(X, Y):
    n = range(len(X))
    Z = []
    for i in n:
        row = []
        for j in n:
            low = high = 0
            for m in n:
                (a, b), (c, d) = X[i][m], Y[m][j]
                if a >= 0 and c >= 0:
                    low += a * c
                    high += b * d
                else:
                    p = (a * c, a * d, b * c, b * d)
                    low += min(p)
                    high += max(p)
            row.append((low, high))
        Z.append(row)
    cut = max(max(abs(a), abs(b)).bit_length() for row in Z for a, b in row) - BITS
    return [[(a >> cut, -(-b >> cut)) for a, b in row] for row in Z] if cut > 0 else Z


def exponential(A):
    """Bounds for exp(A / 2^q), and q. The first 100 terms of the series are summed exactly; since the matrix A / 2^q has norm at most 1/2, all others
    together are smaller than 2^(-600)."""
    n = range(len(A))
    q = max(sum(map(abs, row)) for row in A).bit_length() + 1
    term = [[FACTORIAL << (100 * q) if i == j else 0 for j in n] for i in n]
    total = [row[:] for row in term]
    for k in range(1, 101):
        term = [[sum(row[m] * A[m][j] for m in n) for j in n] for row in term]
        term = [[x >> q for x in row] for row in term]
        assert all(x % k == 0 for row in term for x in row)
        term = [[x // k for x in row] for row in term]
        total = [[a + b for a, b in zip(r, s)] for r, s in zip(total, term)]
    whole = FACTORIAL << (100 * q)
    return [[((x << BITS) // whole - 1, (x << BITS) // whole + 2) for x in row] for row in total], q


def signs_at(A, first, last=40):
    """For the times t = 2^first, ..., 2^last the set of the signs that certainly occur in exp(tA), and whether all entries are certainly positive."""
    X, q = exponential(A)
    out = []
    for k in range(-q, last + 1):
        if k >= first:
            cells = [x for row in X for x in row]
            out.append(({1 for low, _ in cells if low > 0} | {-1 for _, high in cells if high < 0}, all(low > 0 for low, _ in cells)))
        X = times(X, X)
    return out


def is_eep(A):
    """Numbers a and k such that all entries of (A + aI)^k and (A + aI)^(k+1) are positive. Then all high powers of A + aI are positive, because every large
    number is a sum of numbers k and k+1. So exp(tA) = exp(-at) exp(t(A + aI)) is positive for all large t: in the power series only finitely many terms are not
    positive. As a second test exp(tA) has to be positive for t = 2^36, ..., 2^40."""
    n = range(len(A))
    size = max(sum(map(abs, row)) for row in A).bit_length()
    for e in range(0, 2 * size + 8, 2):
        B = [[(A[i][j] + (i == j) * 2 ** e,) * 2 for j in n] for i in n]
        X = B
        for _ in range(60):
            if all(low > 0 for row in X for low, _high in row) and all(low > 0 for row in times(X, B) for low, _high in row):
                return all(positive for _, positive in signs_at(A, 36))
            X = times(X, X)
    return False


# Digraphs are dictionaries: vertex -> set of the vertices to which its arcs lead.

def reach(G, a):
    seen, new = {a}, [a]
    while new:
        for y in G[new.pop()] - seen:
            seen.add(y)
            new.append(y)
    return seen


def without(G, a):
    return {x: ys - {a} for x, ys in G.items() if x != a}


def contract(G, a, b):
    """The arc (a, b) becomes the vertex a."""
    H = {x: {a if y == b else y for y in ys} - {x} for x, ys in G.items() if x not in (a, b)}
    H[a] = (G[a] | G[b]) - {a, b}
    return H


def tame(G, w):
    """The recursion (3.1)."""
    H = without(G, w)
    for a in G[w]:
        for b in (x for x in H if w in G[x]):
            if b not in reach(H, a):
                continue
            if a == b:
                if not tame(H, a):
                    return False
            else:
                direct = {x: set(ys) for x, ys in H.items()}
                direct[a].discard(b)
                if b not in H[a] or b in reach(direct, a) or not tame(contract(H, a, b), a):
                    return False
    return True


def conditions(S):
    """(A), (B), (C), (D) of Theorem 1.1 for a pattern with one negative entry outside the diagonal."""
    V = range(len(S))
    (s, t), = [(i, j) for i in V for j in V if i != j and S[i][j] < 0]
    G = {i: {j for j in V if j != i and S[i][j] > 0} for i in V}
    a = all(len(reach(G, i)) == len(S) for i in V) and G[t] == {s} and [i for i in V if s in G[i]] == [t]
    b = max(S[s][s], S[t][t]) <= 0
    c = any(S[i][i] >= 0 for i in V if i not in (s, t))
    bound = [i for i in V if i not in (s, t) and S[i][i] < 0]
    Y = {i: {j for j in bound if j in G[i]} | ({'w'} if t in G[i] else set()) for i in bound}
    Y['w'] = {i for i in bound if i in G[s]}
    return a, b, c, tame(Y, 'w')


def table(text, n):
    signs = iter({'+': 1, '-': -1, '0': 0}[x] for x in text)
    return [[0 if i == j else next(signs) for j in range(n)] for i in range(n)]


def relabelled(S):
    n = range(len(S))
    return {tuple(S[p[i]][p[j]] for i in n for j in n) for p in itertools.permutations(n)}


def random_matrix(S, rnd):
    top = rnd.choice((3, 30, 3000))
    return [[x * int(top ** rnd.random()) for x in row] for row in S]


def random_pattern(n, rnd):
    """One negative entry (0, n-1); inner vertices are added one after another into arcs or paths, so that (A) holds; then a few more arcs."""
    t = n - 1
    S = [[0] * n for _ in range(n)]
    S[0][t], S[t][0] = -1, 1
    done = []
    rest = list(range(1, t))
    rnd.shuffle(rest)
    while rest:
        k = rnd.randint(1, min(len(rest), 4))
        path, rest = rest[:k], rest[k:]
        for x, y in zip([rnd.choice([0] + done)] + path, path + [rnd.choice([t] + done)]):
            S[x][y] = 1
        done += path
    for x in [0] + done:
        for y in done + [t]:
            if x != y and (x, y) != (0, t) and rnd.random() < 0.08:
                S[x][y] = 1
    for x in range(n):
        S[x][x] = rnd.choice((0, -1)) if x in (0, t) else rnd.choice((0, 1, -1, -1, -1, -1))
    return S


def main():
    start, rnd = time.time(), random.Random(2612)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, 'orders45.json')) as f:
        lists = json.load(f)
    with open(os.path.join(here, 'matrices.json')) as f:
        matrices = json.load(f)

    for name, A, _kind in matrices['paper'] + matrices['random']:
        S = [[(x > 0) - (x < 0) for x in row] for row in A]
        late = signs_at(A, 20)
        assert any(-1 in signs for signs, _ in late), name
        if name[0] in 'bcde' or name in [r[0] for r in matrices['random']]:
            wrong = [x for x, ok in zip('ABCD', conditions(S)) if not ok]
            assert wrong == ([name[-2]] if name[0] in 'bcde' else ['D']), name
    print('%5.1f s  each of the %d + %d matrices has a certainly negative entry in exp(tA) for some t = 2^k with 20 <= k <= 40'
          % (time.time() - start, len(matrices['paper']), len(matrices['random'])), flush=True)

    # The lists of orders 4 and 5: every arc set is tested, and every class on the list is written out.
    for n, wanted in ((4, 6912), (5, 3340480)):
        inner, found = range(1, n - 1), set()
        places = [(0, i) for i in inner] + [(i, n - 1) for i in inner] + list(itertools.permutations(inner, 2))
        for chosen in range(2 ** len(places)):
            S = [[-int(i in inner and j == i) for j in range(n)] for i in range(n)]
            S[0][n - 1], S[n - 1][0], S[1][1] = -1, 1, 0
            for k, (i, j) in enumerate(places):
                S[i][j] = chosen >> k & 1
            a, b, c, d = conditions(S)
            if a:
                assert b and c and d
                found.add(tuple(0 if i == j else S[i][j] for i in range(n) for j in range(n)))
        listed = set()
        for text in lists['one'][str(n)]:
            new = relabelled(table(text, n))
            assert not new & listed
            listed |= new
        assert found == {x for x in listed if x[n - 1] < 0 and x[n * (n - 1)] > 0}
        diagonals = 4 * (3 ** (n - 2) - 1)                                       # two times 0 or -, not all of the others -
        assert len(listed) * diagonals == wanted, (n, len(listed) * diagonals)
    print('%5.1f s  one negative entry: %d classes of order 4 and %d of order 5 without diagonals, 6912 and 3340480 patterns; (D) holds for all of them'
          % (time.time() - start, len(lists['one']['4']), len(lists['one']['5'])), flush=True)

    tested = 0
    for kind, n, wanted in (('common', 4, 864), ('common', 5, 142560), ('pairs', 5, 5760)):
        listed, total = set(), 0
        for text in lists[kind][str(n)]:
            S = table(text, n)
            new = relabelled(S)
            assert not new & listed
            listed |= new
            V = range(n)
            minus = [(i, j) for i in V for j in V if S[i][j] < 0]
            G = {i: {j for j in V if S[i][j] > 0} for i in V}
            assert len(minus) == 2 and all(len(reach(G, i)) == n for i in V)
            assert all(G[t] == {s} and [i for i in V if s in G[i]] == [t] for s, t in minus)
            meet = {i for i, _ in minus} & {j for _, j in minus}
            assert len(meet) == (kind == 'common') and len({x for p in minus for x in p}) == 4 - len(meet)
            if kind == 'pairs':
                assert not any(all(p[k] in G[p[k - 1]] for k in V) for p in itertools.permutations(V))
            single = [i for i in V if i not in {x for p in minus for x in p}]
            ends = [i for i in V if i not in single and i not in meet]
            for diagonal in itertools.product((0, -1, 1), repeat=n):
                if any(diagonal[i] > 0 for i in V if i not in single):
                    continue
                if not (any(diagonal[i] >= 0 for i in single) or kind == 'common' and all(diagonal[i] == 0 for i in ends)):
                    continue
                total += len(new)
                if n == 4 or rnd.random() < 0.2:
                    for i in V:
                        S[i][i] = diagonal[i]
                    tested += 1
                    assert is_eep(random_matrix(S, rnd)), S
        assert total == wanted, (kind, n, total)
    print('%5.1f s  two negative entries: 864, 142560 and 5760 patterns; %d random matrices for them, all are EEP' % (time.time() - start, tested), flush=True)

    good = bad = 0
    while good < 120:
        S = random_pattern(rnd.randint(4, 7), rnd)
        ok = conditions(S)
        assert ok[0] and ok[1]
        bad += ok == (True, True, True, False)
        if all(ok):
            good += 1
            assert is_eep(random_matrix(S, rnd)), S
    print('%5.1f s  Theorem 1.1: %d random matrices of order 4 to 7 for patterns that satisfy the conditions (by (3.1)), all are EEP; %d random patterns\n'
          '         on the way satisfied (A), (B) and (C), but not (D)' % (time.time() - start, good, bad), flush=True)
    print('CONFIRMED')


if __name__ == '__main__':
    main()
