"""Exact minimum vertex cover size, N<=40, least CPU.

Kernel first: leaf/isolated peeling, connected components, Koenig
matching on bipartite components.  Hard cores go to a bit-parallel
maximum-clique search on the complement (colouring bound, only
colour classes that can beat the incumbent are recorded), since a
minimum cover is the complement of a maximum independent set.
Edge lines repeat across a batch, so each distinct line is parsed
once and cached as (u, bit(v), v, bit(u)).
"""
import os

BITS = [1 << i for i in range(40)]


def bbmc(adj, mask):
    # alpha of the induced subgraph on mask, as a clique in complement.
    # cadj[v] = {v} plus non-neighbours of v inside mask.
    cadj = [mask ^ adj[v] for v in range(len(adj))]
    nc = [~c for c in cadj]
    best = 0
    avail = mask
    while avail:
        b = avail & -avail
        best += 1
        avail &= cadj[b.bit_length() - 1] ^ b

    def expand(depth, C):
        nonlocal best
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
                    Q &= nc[v]
            else:
                while Q:
                    b = Q & -Q
                    v = b.bit_length() - 1
                    P ^= b
                    Q &= nc[v]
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
        if bip:
            left = c0 if c0.bit_count() <= c1.bit_count() else c1
            mvc += konig(adj, left, n)
        else:
            mvc += seen.bit_count() - bbmc(adj, seen)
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
        lines = f.read().split(b"\n")
    cache = {}
    get = cache.get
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
            adj[e[0]] |= e[1]
            adj[e[2]] |= e[3]
        i += m
        out.append(str(solve_one(n, adj)))
    with open(out_path, "w") as f:
        f.write("\n".join(out) + "\n")
    os._exit(0)


if __name__ == "__main__":
    main()
