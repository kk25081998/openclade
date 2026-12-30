"""Checks of Algorithm 1 of Hopkins and St John (2021) with every tied label kept as one indeterminate label.
Python 3.8 or later, no other packages:  python3 tie_rule_checks.py

A tip is None (structure absent) or a tuple of states. Trees are nested pairs of tip numbers. Costs are exact fractions."""
import itertools, random, sys, time
from fractions import Fraction as F
BIG = F(10 ** 6)

def newick(t, tips): return ('-' if tips[t] is None else ''.join(map(str, tips[t]))) if isinstance(t, int) else '(' + newick(t[0], tips) + ',' + newick(t[1], tips) + ')'

def exact(t, tips, al, m):
    """the least total over all states of the internal nodes (Sankoff's method, one cost for each combination of states)"""
    S = [None] + list(itertools.product((0, 1), repeat=m))
    c = lambda x, y: F(0) if x is None and y is None else F(1) if (x is None) != (y is None) else al * sum(a != b for a, b in zip(x, y)) / m
    def f(t):
        if isinstance(t, int): return {s: (F(0) if s == tips[t] else BIG) for s in S}
        A, B = f(t[0]), f(t[1]); return {s: min(A[q] + c(s, q) for q in S) + min(B[q] + c(s, q) for q in S) for s in S}
    return min(f(t).values())

def algorithm1(t, tips, al, m, big=BIG, trace=None):
    """a(n), p(n) and one label for each node; all labels that tie for p(n) are merged, character by character"""
    anything = tuple(frozenset((0, 1)) for _ in range(m))
    def f(t):
        if isinstance(t, int): return (F(0), big, anything) if tips[t] is None else (big, F(0), tuple(frozenset((s,)) for s in tips[t]))
        (a1, p1, L1), (a2, p2, L2) = f(t[0]), f(t[1])
        miss = sum(not (u & v) for u, v in zip(L1, L2)); fit = tuple((u & v) or (u | v) for u, v in zip(L1, L2))
        o = [(p1 + p2 + al * miss / m, fit), (a1 + p2 + 1, L2), (p1 + a2 + 1, L1), (a1 + a2 + 2, anything)]
        a = min(a1 + a2, a1 + p2 + 1, p1 + a2 + 1, p1 + p2 + 2); p = min(q[0] for q in o); tied = [l for c, l in o if c == p]
        L = tuple(frozenset().union(*[l[j] for l in tied]) for j in range(m))
        if trace is not None: trace.append((newick(t, tips), a, p, L))
        return a, p, L
    a, p, _ = f(t); return min(a, p)

def shapes(k):
    def sh(n): return ['x'] if n == 1 else [(l, r) for i in range(1, n // 2 + 1) for l in sh(i) for r in sh(n - i)]
    def lab(s, it): return next(it) if s == 'x' else (lab(s[0], it), lab(s[1], it))
    return [lab(s, iter(range(k))) for s in sh(k)]

def example():
    tips = [(0, 0), (1, 1), None, (0, 0), None, (0, 0), None, (1, 0)]; t = 7
    for i in range(6, -1, -1): t = (i, t)
    tr = []; s = algorithm1(t, tips, F(1), 2, trace=tr)
    print('Eight taxa, alpha 1: minimum', float(exact(t, tips, F(1), 2)), '| Algorithm 1 with indeterminate labels', float(s))
    for n, a, p, L in tr: print(f'  {n:38s} absent {float(a)}  present {float(p)}  label', ','.join('0/1' if len(x) == 2 else str(min(x)) for x in L))

def random_trees(number=20000, seed=5):
    rng = random.Random(seed); up = down = n_ = three = 0
    def rt(ids):
        if len(ids) == 1: return ids[0]
        k = rng.randint(1, len(ids) - 1); return (rt(ids[:k]), rt(ids[k:]))
    for _ in range(number):
        n = rng.randint(6, 12); m = rng.randint(1, 3); al = rng.choice((F(1), F(1, 2))); tips = [None if rng.random() < .4 else tuple(rng.randint(0, 1) for _ in range(m)) for _ in range(n)]
        if all(x is None for x in tips): continue
        t = rt(list(range(n))); e = exact(t, tips, al, m); q = algorithm1(t, tips, al, m); n_ += 1; up += q > e; down += q < e; three += algorithm1(t, tips, al, m, big=F(3)) != q
    print(f'Random trees of 6 to 12 taxa: {n_}, above the minimum {up}, below {down}; score changed by 3 instead of a large value at the tips: {three}')

def kinds(m, al2, nmax, tmax):
    """Every tree and coding of n taxa. Subtrees with the same cost vector, algorithm's scores and label behave alike, so one of each kind is kept.
    Costs are in units of 1/(2m); al2 = 2 alpha."""
    C = 2 * m; w = al2; S = list(itertools.product((0, 1), repeat=m)); B = 10 ** 6; full = (3,) * m; k_ = len(S)
    D = [[w * sum(x != y for x, y in zip(s, q)) for q in S] for s in S]
    def norm(v, a, p, L): b = min(v); return (tuple(min(x - b, B) for x in v), min(a - b, B), min(p - b, B), L)
    K = {1: {norm((0,) + (B,) * k_, 0, B, full): '-'}}
    for i, s in enumerate(S): K[1][norm((B,) + tuple(0 if q == i else B for q in range(k_)), B, 0, tuple(1 << x for x in s))] = ''.join(map(str, s))
    seen = {}; t0 = time.time(); up = {}
    def lift(v):
        if v not in up: mp = min(v[1:]); up[v] = (min(v[0], mp + C),) + tuple(min(v[0] + C, min(v[1 + q] + D[i][q] for q in range(k_))) for i in range(k_))
        return up[v]
    for n in range(2, nmax + 1):
        K[n] = {}
        for i in range(1, n // 2 + 1):
            for (v1, a1, p1, L1), s1 in K[i].items():
                u1 = lift(v1)
                for (v2, a2, p2, L2), s2 in K[n - i].items():
                    v = tuple(x + y for x, y in zip(u1, lift(v2))); miss = 0; ft = []
                    for x, y in zip(L1, L2):
                        if x & y: ft.append(x & y)
                        else: ft.append(x | y); miss += w
                    o = ((p1 + p2 + miss, ft), (a1 + p2 + C, L2), (p1 + a2 + C, L1), (a1 + a2 + 2 * C, full))
                    a = min(a1 + a2, a1 + p2 + C, p1 + a2 + C, p1 + p2 + 2 * C); p = min(x[0] for x in o); L = [0] * m
                    for c, l in o:
                        if c == p: L = [x | y for x, y in zip(L, l)]
                    k = norm(v, a, p, tuple(L))
                    if k not in K[n]: K[n][k] = '(' + s1 + ',' + s2 + ')'
                    d = min(a, p) - min(v)
                    if d: seen.setdefault('above' if d > 0 else 'below', (n, '(' + s1 + ',' + s2 + ')', abs(d) / C))
            if time.time() - t0 > tmax: break
        else:
            if len(seen) == 2: break
            continue
        n -= 1; break
    print(f'{m} dependent character(s), alpha {al2 / 2}: every tree and coding up to {n} taxa ({time.time() - t0:.0f} s).', '; '.join(f'first {q} the minimum at {r[0]} taxa, by {r[2]}: {r[1]}' for q, r in seen.items()) or 'never off the minimum'); sys.stdout.flush()
    return seen

if __name__ == '__main__':
    example(); random_trees(); sys.stdout.flush()
    for m, al2, nmax in ((1, 2, 12), (1, 1, 12), (2, 2, 13), (2, 1, 13)): 
        for q, (n, s, d) in kinds(m, al2, nmax, 150).items():           # score the first cases again with the two plain functions
            tips = []; it = s.replace('(', ' ( ').replace(')', ' ) ').replace(',', ' ').split()
            def rd():
                x = it.pop(0)
                if x != '(': tips.append(None if x == '-' else tuple(map(int, x))); return len(tips) - 1
                l = rd(); r = rd(); it.pop(0); return (l, r)
            t = rd(); print('   ', q, 'again: minimum', float(exact(t, tips, F(al2, 2), m)), 'algorithm', float(algorithm1(t, tips, F(al2, 2), m)))
