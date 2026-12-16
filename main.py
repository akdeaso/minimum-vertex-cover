"""Exact minimum vertex cover size, N<=40, least CPU.

Kernel first: leaf/isolated peeling, connected components, Koenig
matching on bipartite components.  Hard cores go to a bit-parallel
maximum-clique search on the complement (colour-cutoff bound: only
colour classes that can beat the incumbent are recorded, incumbent
from a 4-seed greedy independent set), since a minimum cover is the
complement of a maximum independent set.  No vertex remapping: the
colouring loop runs on the original adjacency masks (Q &= adj[v]
grows a clique of the original graph, i.e. a colour class of the
complement).  Edge lines are looked up in a prefilled table of all
40x39 possible lines, so parsing is one dict hit per edge; identical
graphs in a batch are answered from a cache.
"""
import os

BITS = [1 << i for i in range(40)]


def bbmc(adj, mask):
    # alpha of the induced subgraph on mask, as a clique in complement.
    # cadj[v] = {v} plus non-neighbours of v inside mask.
    cadj = [mask ^ a for a in adj]
    best = 0
    # Multi-seed greedy incumbent, gated to hard cores: on small masks
    # the extra passes cost more than the pruning they buy.
    seeds = 4 if mask.bit_count() >= 28 else 1
    for s in range(seeds):
        avail = mask
        cnt = 0
        while avail:
            if s == 0:
                b = avail & -avail
            elif s == 1:
                b = 1 << (avail.bit_length() - 1)
            elif s == 2:
                x = avail >> 20
                b = (x & -x) << 20 if x else avail & -avail
            else:
                x = avail & 1048575
                b = 1 << (x.bit_length() - 1) if x else avail & -avail
            cnt += 1
            avail &= cadj[b.bit_length() - 1] ^ b
        if cnt > best:
            best = cnt

    def expand(depth, C):
        nonlocal best
        # Cheap popcount prune before paying for a colouring.
        if C.bit_count() <= best - depth:
            return
        lst = []
        col = 0
        P = C
        k = best - depth
        ap = lst.append
        while P:
            col += 1
            Q = P
            if col > k:
                c64 = col << 6
                while Q:
                    b = Q & -Q
                    v = b.bit_length() - 1
                    ap(v + c64)
                    P ^= b
                    Q &= adj[v]
            else:
                while Q:
                    b = Q & -Q
                    v = b.bit_length() - 1
                    P ^= b
                    Q &= adj[v]
        while lst:
            code = lst.pop()
            if depth + (code >> 6) <= best:
                return
            v = code & 63
            bv = BITS[v]
            new = C & cadj[v] ^ bv
            if new:
                expand(depth + 1, new)
            elif depth + 1 > best:
                best = depth + 1
            C ^= bv

    expand(0, mask)
    return best


def konig(adj, left, n):
    # Maximum matching from the left colour class: greedy first,
    # augmenting paths only for vertices greedy left unmatched.
    match_r = [-1] * n
    matched = 0
    res = 0
    unmatched = []
    m = left
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        nb = adj[u] & ~matched
        if nb:
            v = (nb & -nb).bit_length() - 1
            match_r[v] = u
            matched |= BITS[v]
            res += 1
        else:
            unmatched.append(u)

    def augment(u, seen):
        mm = adj[u]
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            if seen[v]:
                continue
            seen[v] = 1
            if match_r[v] < 0 or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    for u in unmatched:
        if augment(u, bytearray(n)):
            res += 1
    return res


def solve_one(n, adj):
    alive = (1 << n) - 1
    alpha = 0
    deg = list(map(int.bit_count, adj))
    if deg and min(deg) <= 1:
        q = [v for v in range(n) if deg[v] <= 1]
        inq = bytearray(n)
        for v in q:
            inq[v] = 1
        qi = 0
        while qi < len(q):
            v = q[qi]
            qi += 1
            if not (alive >> v & 1) or deg[v] > 1:
                continue
            alpha += 1
            alive &= ~(1 << v)
            if deg[v] == 1:
                u = (adj[v] & alive).bit_length() - 1
                alive &= ~(1 << u)
                m = adj[u] & alive
                while m:
                    b = m & -m
                    w = b.bit_length() - 1
                    m ^= b
                    deg[w] -= 1
                    if deg[w] <= 1 and not inq[w]:
                        inq[w] = 1
                        q.append(w)
        if not alive:
            return n - alpha
    mvc = 0
    rest = alive
    while rest:
        start = (rest & -rest).bit_length() - 1
        seen = 1 << start
        level = seen
        c0 = c1 = 0
        parity = 0
        bip = True
        while level:
            if parity:
                c1 |= level
            else:
                c0 |= level
            nb = 0
            m = level
            while m:
                b = m & -m
                nb |= adj[b.bit_length() - 1]
                m ^= b
            nb &= alive
            if bip and nb & (c1 if parity else c0):
                bip = False
            level = nb & ~seen
            seen |= level
            parity ^= 1
            if not bip and seen == alive:
                break
        rest &= ~seen
        sz = seen.bit_count()
        if sz <= 2:
            mvc += sz - 1
        elif bip:
            left = c0 if c0.bit_count() <= c1.bit_count() else c1
            mvc += konig(adj, left, n)
        else:
            mvc += sz - bbmc(adj, seen)
    return mvc + n - alpha - alive.bit_count()


def main():
    try:
        name = os.listdir("/input")[0]
        in_path = "/input/" + name
        out_path = "/output/" + name.rsplit(".", 1)[0] + ".out"
    except Exception:
        import sys
        in_path, out_path = sys.argv[1], sys.argv[2]
    with open(in_path, "rb") as f:
        data = f.read()
    lines = data.split(b"\n")
    # Prefilling all 1560 edge lines only pays for itself on larger
    # batches; small inputs build the same table lazily per line seen.
    if len(data) > 24000:
        num = [str(i).encode() for i in range(40)]
        cache = {num[u] + b" " + num[v]: (u, BITS[v], v, BITS[u])
                 for u in range(40) for v in range(40) if u != v}
    else:
        cache = {}
    get = cache.get
    seen_graphs = {}
    out = []
    i = 1
    for _ in range(int(lines[0])):
        a, b = lines[i].split()
        n = int(a)
        m = int(b)
        i += 1
        adj = [0] * n
        for line in lines[i:i + m]:
            e = get(line)
            if e is None:
                x, y = line.split()
                u = int(x)
                v = int(y)
                e = (u, BITS[v], v, BITS[u])
                cache[line] = e
            u, bv, v, bu = e
            adj[u] |= bv
            adj[v] |= bu
        i += m
        if n >= 30:
            key = tuple(adj)
            ans = seen_graphs.get(key)
            if ans is None:
                ans = solve_one(n, adj)
                seen_graphs[key] = ans
        else:
            ans = solve_one(n, adj)
        out.append(str(ans))
    with open(out_path, "w") as f:
        f.write("\n".join(out) + "\n")
    os._exit(0)


if __name__ == "__main__":
    main()
