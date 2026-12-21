"""Exact small-case laboratory for the density of connected sets of graphs.

Reference: Huiting Cai, Hangdi Chen, Yaojun Chen,
"On the density of connected sets of graphs", arXiv:2612.30373v1
(submitted 18 Dec 2026).

For a connected graph G of order n, C(G) is the family of nonempty
vertex sets inducing a connected subgraph, N(G) = |C(G)|,
S(G) = sum_{U in C(G)} |U|, A(G) = S(G)/N(G) and D(G) = A(G)/n.

Everything here is exact: graphs are adjacency bitmasks, connected
sets are enumerated (subset oracle, cross-checked by a reverse-search
enumerator), and densities are fractions.Fraction.  The proof objects
of the paper are implemented literally:

* Section 2: the families X, Y, W, J, the bipartite graph H defined
  by induced (x, U)-paths, the injection phi of Lemma 2.4 and the
  augmented bipartite graph F (Lemmas 2.5-2.6), giving
  2S - nN = n + |W| - |Y| >= n for delta(G) >= 3 (Theorem 1.4),
  and the same via H alone for 2-connected graphs.
* Section 3: V1/V2/V3, the ordered pairs P(G), the expanded
  block-cut tree with the discharging assignment of Lemma 3.3
  (including Claim 1's per-node charge cap), alpha/beta, the
  families L and I with the injection eta of Lemma 3.4, and the
  summed identity (8) behind D(G) <= 5/6 - 6/(5n) (Theorem 1.6).

Standard library only.
"""

from fractions import Fraction
from itertools import combinations

__all__ = [
    "Graph", "complete", "path", "cycle", "star", "complete_bipartite",
    "wheel", "petersen", "hypercube", "ladder", "circular_ladder",
    "necklace", "join_minimiser", "friendship", "barbell", "bridged_cubic",
    "connected_masks", "connected_masks_reverse_search", "stats",
    "size_profile", "inclusion_counts", "cut_vertices", "components_of",
    "is_connected_mask", "families_xywj", "bipartite_h", "phi_injection",
    "bipartite_f", "v123_p", "blocks", "block_cut_tree", "charge_assignment",
    "alpha_beta", "families_li", "eta_injection", "upper_bound",
    "lower_bound_corollary", "all_connected_graphs", "triangles",
]


class Graph:
    """Simple undirected graph on vertices 0..n-1, adjacency bitmasks."""

    __slots__ = ("n", "adj")

    def __init__(self, n, edges=()):
        self.n = n
        adj = [0] * n
        for a, b in edges:
            if a == b:
                raise ValueError("loop")
            adj[a] |= 1 << b
            adj[b] |= 1 << a
        self.adj = tuple(adj)

    @classmethod
    def from_adj(cls, adj):
        g = cls.__new__(cls)
        g.n = len(adj)
        g.adj = tuple(adj)
        return g

    def edges(self):
        return [(a, b) for a in range(self.n) for b in range(a + 1, self.n)
                if self.adj[a] >> b & 1]

    def degree(self, v):
        return self.adj[v].bit_count()

    def degrees(self):
        return [self.degree(v) for v in range(self.n)]

    def min_degree(self):
        return min(self.degrees()) if self.n else 0

    def induced(self, mask):
        """Induced subgraph on mask, relabelled in increasing order."""
        verts = [v for v in range(self.n) if mask >> v & 1]
        pos = {v: i for i, v in enumerate(verts)}
        adj = []
        for v in verts:
            m = 0
            nb = self.adj[v] & mask
            while nb:
                lsb = nb & -nb
                m |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            adj.append(m)
        return Graph.from_adj(adj), verts

    def without_vertex(self, v):
        return self.induced(((1 << self.n) - 1) ^ (1 << v))[0]

    def is_connected(self):
        return self.n > 0 and is_connected_mask(self, (1 << self.n) - 1)

    def is_2connected(self):
        if self.n < 3 or not self.is_connected():
            return False
        return all(self.without_vertex(v).is_connected()
                   for v in range(self.n))

    def complement_edges_count(self):
        return self.n * (self.n - 1) // 2 - len(self.edges())

    def __repr__(self):
        return f"Graph(n={self.n}, edges={self.edges()})"


# ---------------------------------------------------------------- families

def complete(n):
    return Graph(n, combinations(range(n), 2))


def path(n):
    return Graph(n, [(i, i + 1) for i in range(n - 1)])


def cycle(n):
    return Graph(n, [(i, (i + 1) % n) for i in range(n)])


def star(n):
    return Graph(n, [(0, i) for i in range(1, n)])


def complete_bipartite(a, b):
    return Graph(a + b, [(i, a + j) for i in range(a) for j in range(b)])


def wheel(n):
    """Wheel on n vertices: hub 0 plus rim cycle 1..n-1."""
    return Graph(n, [(0, i) for i in range(1, n)]
                 + [(i, 1 + i % (n - 1)) for i in range(1, n)])


def petersen():
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    return Graph(10, outer + inner + spokes)


def hypercube(d):
    n = 1 << d
    return Graph(n, [(v, v ^ (1 << i)) for v in range(n) for i in range(d)
                     if v < v ^ (1 << i)])


def ladder(m):
    """2 x m ladder (P_m square K_2), order 2m."""
    e = [(i, i + 1) for i in range(m - 1)]
    e += [(m + i, m + i + 1) for i in range(m - 1)]
    e += [(i, m + i) for i in range(m)]
    return Graph(2 * m, e)


def circular_ladder(m):
    """C_m square K_2 (prism), order 2m."""
    e = [(i, (i + 1) % m) for i in range(m)]
    e += [(m + i, m + (i + 1) % m) for i in range(m)]
    e += [(i, m + i) for i in range(m)]
    return Graph(2 * m, e)


def necklace(k):
    """Cubic necklace: k diamonds (K4 minus an edge) in a ring.

    Diamond i has vertices (a, b, c, d) = (4i, 4i+1, 4i+2, 4i+3) with
    edges ab, ac, bc, ad, bd (a, b of degree 3 inside the diamond;
    c, d of degree 2), and d of diamond i is joined to c of diamond
    i+1 (mod k).  The result is 3-regular on 4k vertices for k >= 2.
    This is the diamond-ring necklace family whose density tends to
    5/6 (Vince, quoted in the paper's remark after Theorem 1.6).
    """
    if k < 2:
        raise ValueError("necklace needs k >= 2")
    e = []
    for i in range(k):
        a, b, c, d = 4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3
        e += [(a, b), (a, c), (b, c), (a, d), (b, d)]
        e.append((d, 4 * ((i + 1) % k) + 2))
    return Graph(4 * k, e)


def join_minimiser(n, k):
    """H_{n,k} = K_k join (K_1 union K_{n-k-1}) (Chen-Ma minimiser)."""
    e = list(combinations(range(k), 2))
    e += [(i, j) for i in range(k) for j in range(k, n)]
    e += list(combinations(range(k + 1, n), 2))
    return Graph(n, e)


def friendship(k):
    """k triangles sharing one common vertex, order 2k+1."""
    e = []
    for i in range(k):
        a, b = 1 + 2 * i, 2 + 2 * i
        e += [(0, a), (0, b), (a, b)]
    return Graph(2 * k + 1, e)


def barbell(a, b):
    """K_a and K_b joined by a single bridge."""
    e = list(combinations(range(a), 2))
    e += [(a + i, a + j) for i, j in combinations(range(b), 2)]
    e.append((a - 1, a))
    return Graph(a + b, e)


def bridged_cubic():
    """Cubic graph on 10 vertices with a bridge.

    Two copies of K4 with one edge subdivided (the subdivision vertex
    has degree 2 inside its copy), joined by a bridge between the two
    subdivision vertices.  Minimum degree 3 but not 2-connected: the
    smallest style of example where the added edges of Lemma 2.5 are
    actually needed.
    """
    e = []
    for off in (0, 5):
        a, b, c, d, x = off, off + 1, off + 2, off + 3, off + 4
        e += [(a, c), (a, d), (b, c), (b, d), (c, d), (a, x), (x, b)]
    e.append((4, 9))
    return Graph(10, e)


# ------------------------------------------------------- connected sets

def is_connected_mask(g, mask):
    if mask == 0:
        return False
    seed = mask & -mask
    seen = seed
    frontier = seed
    while frontier:
        nb = 0
        f = frontier
        while f:
            lsb = f & -f
            nb |= g.adj[lsb.bit_length() - 1]
            f ^= lsb
        frontier = nb & mask & ~seen
        seen |= frontier
    return seen == mask


def connected_masks(g):
    """Subset oracle: every nonempty connected mask, increasing order."""
    return [m for m in range(1, 1 << g.n) if is_connected_mask(g, m)]


def connected_masks_reverse_search(g):
    """Independent enumerator (Tomita-style reverse search).

    Each connected set is generated once, rooted at its smallest
    vertex: candidates are neighbours that may still be added,
    excluded vertices are never added in this branch.
    """
    out = []
    for root in range(g.n):
        forbidden = (1 << root) - 1  # vertices < root
        cand = g.adj[root] & ~forbidden & ~(1 << root)

        def expand(s, cand, excl):
            out.append(s)
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                s2 = s | lsb
                cand2 = cand | (g.adj[v] & ~s2 & ~excl & ~forbidden)
                expand(s2, cand2, excl)
                excl |= lsb

        expand(1 << root, cand, 0)
    return sorted(out)


def stats(g, masks=None):
    """(N, S, A, D) with A, D exact Fractions."""
    if masks is None:
        masks = connected_masks(g)
    n_count = len(masks)
    s_total = sum(m.bit_count() for m in masks)
    return (n_count, s_total, Fraction(s_total, n_count),
            Fraction(s_total, g.n * n_count))


def size_profile(g, masks=None):
    if masks is None:
        masks = connected_masks(g)
    prof = [0] * (g.n + 1)
    for m in masks:
        prof[m.bit_count()] += 1
    return prof


def inclusion_counts(g, masks=None):
    """inc[v] = number of connected sets containing v; sum = S."""
    if masks is None:
        masks = connected_masks(g)
    inc = [0] * g.n
    for m in masks:
        while m:
            lsb = m & -m
            inc[lsb.bit_length() - 1] += 1
            m ^= lsb
    return inc


def triangles(g):
    t = 0
    for a, b, c in combinations(range(g.n), 3):
        if (g.adj[a] >> b & 1) and (g.adj[a] >> c & 1) and (g.adj[b] >> c & 1):
            t += 1
    return t


# ------------------------------------------------------------ cut vertices

def components_of(g, mask):
    """Connected components (as masks) of G[mask]."""
    comps = []
    rest = mask
    while rest:
        seed = rest & -rest
        seen = seed
        frontier = seed
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= g.adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nb & mask & ~seen
            seen |= frontier
        comps.append(seen)
        rest ^= seen
    return comps


def cut_vertices(g, mask=None):
    """Cut vertices of G[mask] (default whole graph), as a set.

    v is a cut vertex if deleting it increases the number of
    components.  For |mask| <= 2 there are none.
    """
    if mask is None:
        mask = (1 << g.n) - 1
    base = len(components_of(g, mask))
    out = set()
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        if len(components_of(g, mask ^ lsb)) > base:
            out.add(v)
        m ^= lsb
    return out


# ------------------------------------------------- Section 2: X, Y, W, H, F

def families_xywj(g, masks=None):
    """The four families of Section 2, as sets of (vertex, mask) pairs."""
    if masks is None:
        masks = connected_masks(g)
    full = (1 << g.n) - 1
    x_fam, y_fam, w_fam, j_fam = set(), set(), set(), set()
    for u in masks:
        outside = full ^ u
        m = outside
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if g.adj[v] & u:
                x_fam.add((v, u))
            else:
                y_fam.add((v, u))
            m ^= lsb
        if u.bit_count() >= 2:
            cv = cut_vertices(g, u)
            m = u
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                if v in cv:
                    w_fam.add((v, u))
                else:
                    j_fam.add((v, u))
                m ^= lsb
    return x_fam, y_fam, w_fam, j_fam


def _induced_paths_from(g, x, forbidden):
    """All induced paths starting at x avoiding forbidden vertices.

    Yields vertex lists [x, v1, ..., vk], k >= 0, each an induced path.
    """
    def rec(path, used):
        yield path
        last = path[-1]
        nb = g.adj[last] & ~used & ~forbidden
        # induced: next vertex may touch only `last` among path vertices
        m = nb
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if g.adj[v] & used == (1 << last):
                yield from rec(path + [v], used | lsb)
            m ^= lsb
    yield from rec([x], 1 << x)


def bipartite_h(g, masks=None):
    """Adjacency of H: dict Y-pair -> set of W-pairs (paper, Section 2).

    (x, U) in Y is joined to (y, Q) in W when some induced (x, U)-path
    P (disjoint from U, only its last vertex y having a neighbour in
    U) satisfies Q = V(P) union U.
    """
    if masks is None:
        masks = connected_masks(g)
    _, y_fam, w_fam, _ = families_xywj(g, masks)
    adj = {p: set() for p in y_fam}
    for (x, u) in y_fam:
        for p in _induced_paths_from(g, x, u):
            if len(p) < 2:
                continue
            y = p[-1]
            if not (g.adj[y] & u):
                continue
            if any(g.adj[v] & u for v in p[:-1]):
                continue
            q = u
            for v in p:
                q |= 1 << v
            if (y, q) in w_fam:
                adj[(x, u)].add((y, q))
    return adj


def phi_injection(g, y, comp_b):
    """Lemma 2.4 injection phi for G_{y,B}, B a component of G - y.

    Returns dict v -> S (mask inside B) for v in B, following the
    paper: T_v = V(I_v) \\ {y} where I_v is the component of
    G_{y,B} - v containing y; if some T_{v'} is empty (at most one),
    phi(v') = B and phi(v) = T_v otherwise.
    """
    verts_b = [v for v in range(g.n) if comp_b >> v & 1]
    t_of = {}
    for v in verts_b:
        rest = (comp_b | (1 << y)) ^ (1 << v)
        for comp in components_of(g, rest):
            if comp >> y & 1:
                t_of[v] = comp ^ (1 << y)
                break
    empty = [v for v in verts_b if t_of[v] == 0]
    assert len(empty) <= 1
    phi = {}
    for v in verts_b:
        phi[v] = comp_b if (empty and v == empty[0]) else t_of[v]
    return phi


def bipartite_f(g, masks=None):
    """F = H plus the added edges of Lemmas 2.5-2.6 (needs delta >= 3
    for the degree conclusions, but the construction is applied
    whenever a Y-vertex has H-degree exactly one).

    Returns (adj_f, adj_h, added) where added maps Y-pair -> W-pair.
    """
    if masks is None:
        masks = connected_masks(g)
    adj_h = bipartite_h(g, masks)
    adj_f = {p: set(s) for p, s in adj_h.items()}
    added = {}
    phi_cache = {}
    for (x, u), nbrs in adj_h.items():
        if len(nbrs) != 1:
            continue
        (y, _q0), = nbrs
        # B = component of G - y containing x
        comp_b = None
        for comp in components_of(g, ((1 << g.n) - 1) ^ (1 << y)):
            if comp >> x & 1:
                comp_b = comp
                break
        key = (y, comp_b)
        if key not in phi_cache:
            phi_cache[key] = phi_injection(g, y, comp_b)
        s = phi_cache[key][x]
        q = u | s | (1 << y)
        added[(x, u)] = (y, q)
        adj_f[(x, u)].add((y, q))
    return adj_f, adj_h, added


# ------------------------------------------- Section 3: V1/V2/V3, P, charge

def v123_p(g):
    """(|V1|, |V2|, |V3|, p(G)) for a connected graph G of order >= 2.

    V1 = non-cut vertices, V2 = cut vertices of degree 2,
    V3 = cut vertices of degree >= 3, and P(G) = {(u, v) : uv edge,
    u not cut in G, v cut in G - u, d_G(v) = 3}; p = |P(G)|.
    """
    cv = cut_vertices(g)
    v1 = v2 = v3 = 0
    for v in range(g.n):
        if v not in cv:
            v1 += 1
        elif g.degree(v) == 2:
            v2 += 1
        else:
            v3 += 1
    p_pairs = []
    for u in range(g.n):
        if u in cv:
            continue
        g_minus_u, verts = g.induced(((1 << g.n) - 1) ^ (1 << u))
        cv_minus = {verts[i] for i in cut_vertices(g_minus_u)}
        m = g.adj[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if v in cv_minus and g.degree(v) == 3:
                p_pairs.append((u, v))
            m ^= lsb
    return v1, v2, v3, p_pairs


def blocks(g):
    """Blocks (biconnected components w.r.t. vertices) as vertex masks.

    Standard DFS edge-stack algorithm.  A bridge forms a block with
    its two endpoints; an isolated vertex forms a singleton block.
    """
    n = g.n
    disc = [-1] * n
    low = [0] * n
    time = [0]
    stack = []
    out = []

    def dfs(v, parent):
        disc[v] = low[v] = time[0]
        time[0] += 1
        children = 0
        m = g.adj[v]
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            m ^= lsb
            if disc[w] == -1:
                children += 1
                stack.append((v, w))
                dfs(w, v)
                low[v] = min(low[v], low[w])
                if low[w] >= disc[v]:
                    comp = set()
                    while True:
                        e = stack.pop()
                        comp.update(e)
                        if e == (v, w) or e == (w, v):
                            break
                    mask = 0
                    for x in comp:
                        mask |= 1 << x
                    out.append(mask)
            elif w != parent and disc[w] < disc[v]:
                stack.append((v, w))
                low[v] = min(low[v], disc[w])
        if parent == -1 and children == 0:
            out.append(1 << v)

    for v in range(n):
        if disc[v] == -1:
            dfs(v, -1)
    return out


def block_cut_tree(g):
    """Expanded block-cut tree T_G.

    Nodes are ('v', vertex) and ('b', block index).  Returns
    (adjacency dict, block masks).
    """
    blks = blocks(g)
    adj = {('v', v): set() for v in range(g.n)}
    for i, mask in enumerate(blks):
        adj[('b', i)] = set()
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            adj[('b', i)].add(('v', v))
            adj[('v', v)].add(('b', i))
            m ^= lsb
    return adj, blks


def charge_assignment(g):
    """Lemma 3.3 discharging, literally as in the paper.

    One unit for each v in V3 and each pair in P(G), assigned by
    rules (i) and (ii).  Returns (charge dict on T_G nodes, T_G
    adjacency, block masks).  Choices the paper leaves open (which
    non-bridge block in rule (i)) are resolved by smallest index.
    """
    adj_t, blks = block_cut_tree(g)
    cv = cut_vertices(g)
    v3 = [v for v in range(g.n) if v in cv and g.degree(v) >= 3]
    _, _, _, p_pairs = v123_p(g)
    charge = {node: 0 for node in adj_t}
    unit_node = {}

    def is_bridge_block(i):
        return blks[i].bit_count() == 2

    for v in v3:
        if len(adj_t[('v', v)]) >= 3:
            node = ('v', v)
        else:
            cand = [i for i, mask in enumerate(blks)
                    if mask >> v & 1 and not is_bridge_block(i)]
            node = ('b', min(cand))
        unit_node[v] = node
        charge[node] += 1
    for (u, v) in p_pairs:
        if v in cv:
            node = unit_node[v]
        else:
            cand = [i for i, mask in enumerate(blks) if mask >> v & 1]
            assert len(cand) == 1
            node = ('b', cand[0])
        charge[node] += 1
    return charge, adj_t, blks


def alpha_beta(g, masks=None):
    """alpha(U), beta(U) for every connected U (Section 3)."""
    if masks is None:
        masks = connected_masks(g)
    mask_set = set(masks)
    full = (1 << g.n) - 1
    alpha, beta = {}, {}
    for u in masks:
        a = b = 0
        m = u
        while m:
            lsb = m & -m
            if u ^ lsb in mask_set:
                a += 1
            m ^= lsb
        m = full ^ u
        while m:
            lsb = m & -m
            if u | lsb in mask_set:
                b += 1
            m ^= lsb
        alpha[u], beta[u] = a, b
    return alpha, beta


def families_li(g, masks=None):
    """L = {(v, U): v cut in G[U], d_{G[U]}(v) = 2} and
    I = {(u, v, S): S connected, (u, v) in P(G[S])} (Section 3)."""
    if masks is None:
        masks = connected_masks(g)
    l_fam, i_fam = set(), set()
    for u in masks:
        if u.bit_count() < 2:
            continue
        sub, verts = g.induced(u)
        cv = cut_vertices(sub)
        for i in cv:
            if sub.degree(i) == 2:
                l_fam.add((verts[i], u))
        _, _, _, p_pairs = v123_p(sub)
        for (a, b) in p_pairs:
            i_fam.add((verts[a], verts[b], u))
    return l_fam, i_fam


def eta_injection(g, masks=None):
    """Lemma 3.4 injection eta: L -> I (needs delta(G) >= 3).

    eta(v, U) = (u, v, U + u) where u is the smallest-labelled
    neighbour of v outside U.  Returns dict (v, U) -> (u, v, S).
    """
    if masks is None:
        masks = connected_masks(g)
    l_fam, _ = families_li(g, masks)
    eta = {}
    for (v, u) in l_fam:
        outside_nb = g.adj[v] & ~u
        assert outside_nb, "delta >= 3 needed"
        lsb = outside_nb & -outside_nb
        w = lsb.bit_length() - 1
        eta[(v, u)] = (w, v, u | lsb)
    return eta


# ------------------------------------------------------------------- bounds

def upper_bound(n):
    """Theorem 1.6: D(G) <= 5/6 - 6/(5n) for delta(G) >= 3."""
    return Fraction(5, 6) - Fraction(6, 5 * n)


def lower_bound_corollary(n):
    """Corollary 1.5: D(G) >= 2^{n-1}/(2^n - 1) for delta(G) >= 3."""
    return Fraction(2 ** (n - 1), 2 ** n - 1)


def all_connected_graphs(n):
    """All labelled connected graphs on n vertices (n <= 6 practical)."""
    pairs = list(combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        g = Graph(n, edges)
        if g.is_connected():
            yield g
