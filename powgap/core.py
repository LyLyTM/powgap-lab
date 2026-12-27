"""Exact census of power-equation fractions g^n = 1 in finite groups.

Inspired by arXiv:2612.39889 (abstract only): for non-square-free n,
the fraction of elements with g^n = 1 in finite nilpotent groups of
bounded derived length whose exponent does not divide n can be
arbitrarily close to 1.  This lab does not reproduce that paper's
construction or proofs.  It computes exact fractions (Fraction) for
explicit families where the mechanism is visible:

* abelian p-groups, where {g : g^n = 1} is a subgroup, so a proper
  solution set has fraction at most 1/p (a probability gap);
* semidirect products C_m ⋊ Q with Q abelian acting by scalars,
  including dihedral / semidihedral / modular groups and an
  "amalgamated dihedral" family C_{2^{k+1}} ⋊ (C_2)^r;
* Heisenberg groups UT_3(Z_m) by a closed power formula;
* unitriangular groups UT_n(F_p), where (I + N)^{p^k} = I + N^{p^k}
  in characteristic p, so for n = p^k + 1 the only obstruction is
  the product of the superdiagonal entries;
* generalised quaternion groups and small named groups (S_3, A_4,
  S_4, SL_2(F_3), ...) as non-nilpotent contrast.

Everything is exact rational arithmetic on explicit finite groups or
closed formulas verified against brute-force census at small size.
"""

from collections import Counter
from fractions import Fraction
from itertools import product, permutations
from math import comb, gcd


def lcm(a, b):
    return a // gcd(a, b) * b


def is_squarefree(n):
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


# ---------------------------------------------------------------- abelian

def abelian_fraction(invariant_factors, n):
    """Fraction of g with g^n = 1 in prod C_{m_i} (additive: n x = 0)."""
    cnt = 1
    tot = 1
    for m in invariant_factors:
        cnt *= gcd(n, m)
        tot *= m
    return Fraction(cnt, tot)


def abelian_exponent(invariant_factors):
    e = 1
    for m in invariant_factors:
        e = lcm(e, m)
    return e


def partitions(total, max_part=None):
    """Partitions of total as nonincreasing tuples."""
    if total == 0:
        yield ()
        return
    if max_part is None:
        max_part = total
    for first in range(min(max_part, total), 0, -1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


def abelian_p_census(p, max_log_order, n):
    """All abelian p-groups with log_p|G| <= max_log_order.

    Returns list of (exponent_tuple, exponent, fraction) for groups
    whose exponent does not divide n.
    """
    out = []
    for total in range(1, max_log_order + 1):
        for exps in partitions(total):
            factors = [p ** e for e in exps]
            exp = abelian_exponent(factors)
            if n % exp != 0:
                out.append((exps, exp, abelian_fraction(factors, n)))
    return out


# ------------------------------------------------------- semidirect cyclic

def semidirect_fraction(m, qs, us, t):
    """Fraction of g^t = 1 in C_m ⋊ Q, Q = prod C_{q_j}.

    Generator j of Q acts on C_m (additive Z_m) by scalar u_j.
    Element (a, e): (a, e)^t has Q-component t*e and C_m-component
    a * (1 + u_e + ... + u_e^{t-1}), u_e = prod u_j^{e_j}.
    """
    cnt = 0
    tot = 0
    for e in product(*[range(q) for q in qs]):
        tot += m
        if any((t * ee) % q for ee, q in zip(e, qs)):
            continue
        u = 1
        for uu, ee in zip(us, e):
            u = u * pow(uu, ee, m) % m
        s = sum(pow(u, j, m) for j in range(t)) % m
        cnt += gcd(s, m)
    return Fraction(cnt, tot)


def semidirect_elements(m, qs, us):
    """Explicit (elements, mul, identity) for small semidirect products."""
    scalars = {}
    for e in product(*[range(q) for q in qs]):
        s = 1
        for u, ee in zip(us, e):
            s = s * pow(u, ee, m) % m
        scalars[e] = s
    elems = [(a, e) for a in range(m)
             for e in product(*[range(q) for q in qs])]

    def mul(x, y):
        a, e = x
        b, f = y
        return ((a + scalars[e] * b) % m,
                tuple((ee + ff) % q for ee, ff, q in zip(e, f, qs)))

    return elems, mul, (0, tuple(0 for _ in qs))


def action_search(m, q, r, t):
    """All scalar actions of (C_q)^r on C_m; fraction distribution."""
    units = [u for u in range(m) if gcd(u, m) == 1 and pow(u, q, m) == 1]
    dist = Counter()
    best = Fraction(-1)
    best_actions = []
    for us in product(units, repeat=r):
        f = semidirect_fraction(m, [q] * r, list(us), t)
        dist[f] += 1
        if f > best:
            best = f
            best_actions = [us]
        elif f == best:
            best_actions.append(us)
    return units, dist, best, best_actions


# ------------------------------------------------------------ generic groups

def order_distribution(elems, mul, ident):
    dist = Counter()
    for g in elems:
        h = g
        o = 1
        while h != ident:
            h = mul(h, g)
            o += 1
        dist[o] += 1
    return dist


def exponent_of(dist):
    e = 1
    for o in dist:
        e = lcm(e, o)
    return e


def fraction_from_orders(dist, t):
    tot = sum(dist.values())
    return Fraction(sum(c for o, c in dist.items() if t % o == 0), tot)


def derived_length(elems, mul, ident, inv):
    """Derived length by iterated commutator subgroups (small groups)."""
    current = list(elems)
    length = 0
    while len(current) > 1:
        comms = set()
        for a in current:
            for b in current:
                comms.add(mul(mul(mul(a, b), inv(a)), inv(b)))
        # subgroup generated by commutators: closure under mul
        subgroup = {ident} | comms
        frontier = list(subgroup)
        while frontier:
            new = []
            for a in frontier:
                for b in list(subgroup):
                    c = mul(a, b)
                    if c not in subgroup:
                        subgroup.add(c)
                        new.append(c)
            frontier = new
        if len(subgroup) == len(current):
            return None  # perfect: derived series does not reach 1
        current = list(subgroup)
        length += 1
    return length


# ------------------------------------------------------------------ UT_3(Z_m)

def ut3_fraction(m, t):
    """Fraction of g^t = 1 in UT_3(Z_m) via (a,b,c)^t formula.

    g^t = (t a, t b, t c + C(t,2) a b).  For each (a, b) with
    t a = t b = 0 mod m, the c-equation has gcd(t, m) solutions
    if C(t,2) a b is divisible by gcd(t, m), else none.
    """
    g = gcd(t, m)
    cnt = 0
    for a in range(m):
        if (t * a) % m:
            continue
        for b in range(m):
            if (t * b) % m:
                continue
            if (comb(t, 2) * a * b) % g == 0:
                cnt += g
    return Fraction(cnt, m ** 3)


def ut3_exponent(m):
    """Exponent of UT_3(Z_m) by census of element orders (small m)."""
    elems = list(product(range(m), repeat=3))

    def mul(x, y):
        a, b, c = x
        d, e, f = y
        return ((a + d) % m, (b + e) % m, (c + a * e + f) % m)

    return exponent_of(order_distribution(elems, mul, (0, 0, 0)))


# --------------------------------------------------------------- UT_n(F_p)

def ut_fp_census(n, p, t):
    """Brute-force fraction of g^t = 1 in UT_n(F_p) (small n, p)."""
    idx = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cnt = 0
    for vals in product(range(p), repeat=len(idx)):
        N = [[0] * n for _ in range(n)]
        for (i, j), v in zip(idx, vals):
            N[i][j] = v
        # (I + N)^t = sum_s C(t, s) N^s
        P = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        res = [[0] * n for _ in range(n)]
        for s in range(1, n):
            P = [[sum(P[i][u] * N[u][j] for u in range(n)) % p
                  for j in range(n)] for i in range(n)]
            c = comb(t, s) % p
            if c:
                for i, j in idx:
                    res[i][j] = (res[i][j] + c * P[i][j]) % p
        if all(res[i][j] == 0 for i, j in idx):
            cnt += 1
    return Fraction(cnt, p ** len(idx))


def ut_fp_exponent(n, p):
    """Exponent of UT_n(F_p): smallest p^k with p^k >= n."""
    e = 1
    while e < n:
        e *= p
    return e


def ut_corner_fraction(p, k):
    """Fraction of g^{p^k} = 1 in UT_{p^k+1}(F_p), closed form.

    (I + N)^{p^k} = I + N^{p^k} in characteristic p.  With
    n = p^k + 1 the only possibly nonzero entry of N^{p^k} is the
    corner, equal to the product of the p^k superdiagonal entries.
    It vanishes iff some superdiagonal entry is 0.
    """
    return 1 - Fraction(p - 1, p) ** (p ** k)


def ut_derived_length(n):
    """Derived length of UT_n over any ring: smallest s with 2^s >= n.

    The s-th derived subgroup consists of matrices vanishing on the
    first 2^s - 1 superdiagonals (commutators add distances, and
    elementary matrices attain the bound).
    """
    if n <= 1:
        return 0
    s = 0
    while 2 ** s < n:
        s += 1
    return s


def ut_log_order(n, p):
    """log_p |UT_n(F_p)| = n(n-1)/2."""
    return n * (n - 1) // 2


# ------------------------------------------------------- quaternion and named

def quaternion_group(m):
    """Generalised quaternion Q_{4m}: a of order 2m, s^2 = a^m,
    s a s^{-1} = a^{-1}.  Elements (i, e) = a^i s^e."""
    elems = [(i, e) for i in range(2 * m) for e in range(2)]

    def mul(x, y):
        i, e = x
        j, f = y
        if e == 0:
            return ((i + j) % (2 * m), f)
        if f == 0:
            return ((i - j) % (2 * m), 1)
        return ((i - j + m) % (2 * m), 0)

    return elems, mul, (0, 0)


def permutation_group(n, pred=None):
    elems = [p for p in permutations(range(n)) if pred is None or pred(p)]

    def mul(a, b):
        return tuple(a[b[i]] for i in range(n))

    return elems, mul, tuple(range(n))


def matrix_group(p, det_pred):
    elems = [(a, b, c, d) for a, b, c, d in product(range(p), repeat=4)
             if det_pred((a * d - b * c) % p)]

    def mul(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return ((a * e + b * g) % p, (a * f + b * h) % p,
                (c * e + d * g) % p, (c * f + d * h) % p)

    return elems, mul, (1, 0, 0, 1)


def named_groups():
    """Small named groups: (name, elems, mul, ident, nilpotent)."""
    def even(p):
        inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p))
                  if p[i] > p[j])
        return inv % 2 == 0

    groups = []
    for name, triple, nilp in [
        ("S3", permutation_group(3), False),
        ("A4", permutation_group(4, even), False),
        ("S4", permutation_group(4), False),
        ("SL2(F3)", matrix_group(3, lambda d: d == 1), False),
        ("GL2(F3)", matrix_group(3, lambda d: d != 0), False),
        ("Q8", quaternion_group(2), True),
        ("Q16", quaternion_group(4), True),
    ]:
        elems, mul, ident = triple
        groups.append((name, elems, mul, ident, nilp))
    return groups
