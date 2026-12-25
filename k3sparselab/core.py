"""Exact laboratory for sparse subsets and balanced partitions in
triangle-free graphs (Li--Li--Wang--Wang, arXiv:2612.40887, abstract
only).

The abstract states: for 1 <= k <= 6 and rational alpha with
7/(6k+6) <= alpha <= 1/k, every triangle-free graph contains k pairwise
disjoint alpha*n-vertex subsets each spanning at most
(1/(k+1)) * (alpha - 1/(k+1)) * n^2 edges; and for k >= 2 and n
sufficiently large divisible by k(k+1), a balanced k-partition with
each part spanning at most n^2 / (k (k+1)^2) edges.  All results are
claimed tight.

This module does not reproduce the proofs.  It computes, exactly
(integers and Fractions, standard library only):

* full censuses of labelled triangle-free graphs for n <= 7 and the
  exact optimum  min over k disjoint s-sets of max spanned edges;
* the complete-bipartite family K_{a,b} in closed form (threshold
  feasibility over the number taken from the small side), including
  the exactly tight subfamily a = n/(k+1);
* the balanced C5 blow-up optimum for k = 1 by composition search;
* Petersen and Mycielski graphs by exact subset search;
* greedy extraction, l_p objectives, ablations (triangles allowed,
  disjointness dropped, balance dropped) and a seeded local search
  on random bipartite graphs.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import random


# ---------------------------------------------------------------- bound

def bound(n, k, s):
    """Abstract bound (1/(k+1)) (alpha - 1/(k+1)) n^2 with alpha=s/n."""
    return Fraction(1, k + 1) * (Fraction(s, n) - Fraction(1, k + 1)) * n * n


def alpha_in_range(n, k, s):
    alpha = Fraction(s, n)
    return Fraction(7, 6 * k + 6) <= alpha <= Fraction(1, k)


# ---------------------------------------------------------------- graphs

def all_edges(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def is_triangle_free(n, edges):
    adj = [0] * n
    for i, j in edges:
        if adj[i] & adj[j]:
            return False
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return True


def subset_counts(n, edges, s):
    """[(mask, spanned_edges)] for every s-subset, lexicographic."""
    out = []
    for comb in combinations(range(n), s):
        mask = 0
        for v in comb:
            mask |= 1 << v
        cnt = sum(1 for i, j in edges if (mask >> i) & 1 and (mask >> j) & 1)
        out.append((mask, cnt))
    return out


def _opt_from_counts(counts, k, s, objective="max"):
    """Exact optimum over k pairwise disjoint s-sets.

    counts: [(mask, spanned)].  objective 'max' minimises the largest
    spanned count; an integer p minimises sum of p-th powers.
    Returns (value, tuple_of_masks)."""
    best = [None, None]

    def rec2(start, used, chosen, cur):
        if best[0] is not None and cur >= best[0]:
            return
        if len(chosen) == k:
            best[0] = cur
            best[1] = tuple(counts[i][0] for i in chosen)
            return
        for idx in range(start, len(counts)):
            mask, c = counts[idx]
            if mask & used:
                continue
            add = c if objective == "max" else c ** objective
            new = max(cur, add) if objective == "max" else cur + add
            if best[0] is not None and new >= best[0]:
                continue
            chosen.append(idx)
            rec2(idx + 1, used | mask, chosen, new)
            chosen.pop()

    rec2(0, 0, [], 0)
    return best[0], best[1]


def opt_sparse(n, edges, k, s):
    """min over k disjoint s-sets of max spanned edges (exact)."""
    return _opt_from_counts(subset_counts(n, edges, s), k, s, "max")[0]


def opt_lp(n, edges, k, s, p):
    """min over k disjoint s-sets of sum of spanned^p (exact)."""
    return _opt_from_counts(subset_counts(n, edges, s), k, s, p)[0]


def greedy_sparse(n, edges, k, s):
    """Repeatedly extract a sparsest s-set (lexicographic ties)."""
    counts = subset_counts(n, edges, s)
    used = 0
    worst = 0
    for _ in range(k):
        cand = [(c, i) for i, (mask, c) in enumerate(counts)
                if not mask & used]
        c, i = min(cand)
        worst = max(worst, c)
        used |= counts[i][0]
    return worst


# ---------------------------------------------------------------- census

def census(n, configs):
    """Full census of labelled triangle-free graphs on n vertices.

    configs: list of (k, s).  Returns dict (k, s) -> dict with
    'dist' Counter of exact optima, 'greedy_gap' Counter of
    greedy-minus-optimum, and 'worst_degseq' Counter of degree
    sequences (with edge count) among graphs attaining the worst
    optimum.  Also returns the total number of triangle-free graphs
    under key 'total'."""
    edges = all_edges(n)
    m = len(edges)
    # subsets per size needed
    sizes = sorted({s for _, s in configs})
    subsets = {s: [sum(1 << v for v in c)
                   for c in combinations(range(n), s)] for s in sizes}
    # for each edge, which subsets (per size) contain both endpoints
    edge_subs = {}
    for s in sizes:
        per_edge = []
        for i, j in edges:
            per_edge.append([t for t, mask in enumerate(subsets[s])
                             if (mask >> i) & 1 and (mask >> j) & 1])
        edge_subs[s] = per_edge
    result = {(k, s): {"dist": Counter(), "greedy_gap": Counter(),
                       "worst": -1, "worst_degseq": Counter()}
              for k, s in configs}
    tuples = {}
    for k, s in configs:
        masks = subsets[s]
        acc = []

        def build(start, used, chosen_idx, k=k, masks=masks, acc=acc):
            if len(chosen_idx) == k:
                acc.append(tuple(chosen_idx))
                return
            for idx in range(start, len(masks)):
                if not masks[idx] & used:
                    chosen_idx.append(idx)
                    build(idx + 1, used | masks[idx], chosen_idx)
                    chosen_idx.pop()

        build(0, 0, [])
        tuples[(k, s)] = acc
    total = [0]
    adj = [0] * n
    chosen = []
    cnt = {s: [0] * len(subsets[s]) for s in sizes}

    def process():
        total[0] += 1
        deg = None
        for k, s in configs:
            cc = cnt[s]
            masks = subsets[s]
            if k == 1:
                opt = min(cc)
            else:
                opt = None
                for tup in tuples[(k, s)]:
                    v = max(cc[i] for i in tup)
                    if opt is None or v < opt:
                        opt = v
                        if opt == 0:
                            break
            r = result[(k, s)]
            r["dist"][opt] += 1
            if k == 1:
                r["greedy_gap"][0] += 1
            else:
                used = 0
                gmax = 0
                for _ in range(k):
                    cand = [(cc[i], i) for i in range(len(cc))
                            if not masks[i] & used]
                    c, i = min(cand)
                    gmax = max(gmax, c)
                    used |= masks[i]
                r["greedy_gap"][gmax - opt] += 1
            if opt >= r["worst"]:
                if deg is None:
                    deg = tuple(sorted(bin(a).count("1") for a in adj))
                if opt > r["worst"]:
                    r["worst"] = opt
                    r["worst_degseq"] = Counter({(len(chosen), deg): 1})
                else:
                    r["worst_degseq"][(len(chosen), deg)] += 1

    def rec(ei):
        if ei == m:
            process()
            return
        i, j = edges[ei]
        rec(ei + 1)                      # exclude
        if not adj[i] & adj[j]:          # include if triangle-free
            adj[i] |= 1 << j
            adj[j] |= 1 << i
            chosen.append(ei)
            for s in sizes:
                cs = cnt[s]
                for t in edge_subs[s][ei]:
                    cs[t] += 1
            rec(ei + 1)
            for s in sizes:
                cs = cnt[s]
                for t in edge_subs[s][ei]:
                    cs[t] -= 1
            chosen.pop()
            adj[i] &= ~(1 << j)
            adj[j] &= ~(1 << i)

    rec(0)
    result["total"] = total[0]
    return result


# ------------------------------------------------------- complete bipartite

def kab_opt(a, b, k, s):
    """Exact optimum for K_{a,b}: k disjoint s-sets minimising the
    maximum spanned edges.  A set taking x vertices from the a-side
    spans x(s-x); feasibility of a threshold T is a bounded subset-sum
    over the allowed x values."""
    lo, hi = max(0, s - b), min(a, s)
    if lo > hi or k * s > a + b:
        return None

    def feasible(T):
        allowed = [x for x in range(lo, hi + 1) if x * (s - x) <= T]
        if not allowed:
            return False
        reach = {0}
        for _ in range(k):
            reach = {r + x for r in reach for x in allowed if r + x <= a}
            if not reach:
                return False
        return any(r >= k * s - b for r in reach)

    lo_t, hi_t = -1, s * s // 4 + 1
    while hi_t - lo_t > 1:
        mid = (lo_t + hi_t) // 2
        if feasible(mid):
            hi_t = mid
        else:
            lo_t = mid
    return hi_t


def kab_violations(n_max=16):
    """(n,k,s,a,opt,bound) where K_{a,n-a} beats the literal abstract
    bound inside the stated alpha range."""
    out = []
    for n in range(4, n_max + 1):
        for k in range(1, 7):
            for s in range(1, n // k + 1):
                if not alpha_in_range(n, k, s):
                    continue
                bd = bound(n, k, s)
                for a in range(1, n):
                    o = kab_opt(a, n - a, k, s)
                    if o is not None and o > bd:
                        out.append((n, k, s, a, o, bd))
    return out


# ------------------------------------------------------------- C5 blow-up

def _compositions(total, parts, cap):
    if parts == 1:
        if total <= cap:
            yield (total,)
        return
    for x in range(max(0, total - cap * (parts - 1)),
                   min(cap, total) + 1):
        for rest in _compositions(total - x, parts - 1, cap):
            yield (x,) + rest


def c5_blowup_opt(m, s):
    """Balanced C5 blow-up (5 parts of size m, complete bipartite
    between cyclically adjacent parts), k=1: min spanned edges of an
    s-set, by exact composition search.  Returns (opt, counts)."""
    best, arg = None, None
    for cs in _compositions(s, 5, m):
        e = sum(cs[i] * cs[(i + 1) % 5] for i in range(5))
        if best is None or e < best:
            best, arg = e, cs
    return best, arg


# ------------------------------------------------------------ named graphs

def petersen():
    e = [(i, (i + 1) % 5) for i in range(5)]
    e += [(i, i + 5) for i in range(5)]
    e += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return 10, sorted({(min(a, b), max(a, b)) for a, b in e})


def mycielski(n, edges):
    adj = {v: set() for v in range(n)}
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    e = list(edges)
    for v in range(n):
        for u in adj[v]:
            e.append((min(n + v, u), max(n + v, u)))
        e.append((n + v, 2 * n))
    return 2 * n + 1, sorted(set(e))


def mycielski_m4():
    n, e = 5, [(min(i, (i + 1) % 5), max(i, (i + 1) % 5)) for i in range(5)]
    return mycielski(n, e)


# ---------------------------------------------------------------- ablations

def opt_unbalanced(n, edges, k):
    """Partition all vertices into k (possibly unequal, nonempty)
    parts minimising the maximum spanned edges.  Exact, small n."""
    # spanned edges for every mask
    span = [0] * (1 << n)
    for mask in range(1 << n):
        span[mask] = sum(1 for i, j in edges
                         if (mask >> i) & 1 and (mask >> j) & 1)
    full = (1 << n) - 1
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def dp(mask, parts):
        if parts == 1:
            return span[mask]
        if mask == 0:
            return 10 ** 9
        # fix lowest set bit in the next part to break symmetry
        low = mask & -mask
        rest = mask ^ low
        best = 10 ** 9
        sub = rest
        while True:
            part = sub | low
            if part != mask:  # leave something for the other parts
                val = max(span[part], dp(mask ^ part, parts - 1))
                best = min(best, val)
            if sub == 0:
                break
            sub = (sub - 1) & rest
        return best

    return dp(full, k)


def local_search_partition(n, edges, k, seed=0, restarts=20):
    """Seeded swap local search for a balanced k-partition (n divisible
    by k) minimising the maximum spanned edges.  Heuristic upper
    bound only."""
    assert n % k == 0
    s = n // k
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    rng = random.Random(seed)
    best_global = None
    for _ in range(restarts):
        perm = list(range(n))
        rng.shuffle(perm)
        part = [0] * n
        for idx, v in enumerate(perm):
            part[v] = idx // s

        def spanned(p):
            return sum(1 for i, j in edges if part[i] == part[j] == p)

        cur = [spanned(p) for p in range(k)]
        improved = True
        while improved:
            improved = False
            cur_max = max(cur)
            for u in range(n):
                for v in range(u + 1, n):
                    if part[u] == part[v]:
                        continue
                    pu, pv = part[u], part[v]
                    part[u], part[v] = pv, pu
                    new = [spanned(p) for p in range(k)]
                    if max(new) < cur_max or (max(new) == cur_max
                                              and sum(new) < sum(cur)):
                        cur = new
                        cur_max = max(cur)
                        improved = True
                    else:
                        part[u], part[v] = pu, pv
        val = max(cur)
        if best_global is None or val < best_global:
            best_global = val
    return best_global


def random_bipartite(a, b, p, seed=0):
    rng = random.Random(seed)
    edges = [(i, a + j) for i in range(a) for j in range(b)
             if rng.random() < p]
    return a + b, edges
