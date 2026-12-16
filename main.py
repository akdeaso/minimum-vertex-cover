"""Minimum vertex cover size for a batch of graphs, N <= 40.

Strategy, cheapest first:
  * peel isolated and leaf vertices (a leaf belongs to some maximum
    independent set, its neighbour to some minimum cover);
  * split what remains into connected components;
  * bipartite components fall to Koenig's theorem (cover = matching);
  * hard cores are solved as a maximum clique in the complement,
    because cover + independent set partition the vertices.

The clique search is bit-parallel and keeps the original vertex
numbering.  Its bound is a greedy colouring of the complement, which
is a clique cover of the original graph: growing one colour class is
just intersecting candidate masks with adjacency rows.  Only classes
coloured above the incumbent gap are recorded for branching (the
colour cutoff), and the incumbent itself comes from a few greedy
independent-set passes seeded at different ends of the vertex range.

Parsing is a table lookup: every possible edge line "u v" maps to the
tuple needed to set both adjacency bits, prefilled for large batches
and built lazily for small ones.  Repeated graphs in one batch are
answered from a memo keyed by their adjacency rows.
"""
import os

BIT = [1 << i for i in range(40)]


def matching_size(adj, left_side, n):
    """Maximum bipartite matching, greedy warm start then augment."""
    partner = [-1] * n
    taken = 0
    size = 0
    waiting = []
    rest = left_side
    while rest:
        low = rest & -rest
        u = low.bit_length() - 1
        rest ^= low
        free = adj[u] & ~taken
        if free:
            v = (free & -free).bit_length() - 1
            partner[v] = u
            taken |= BIT[v]
            size += 1
        else:
            waiting.append(u)

    def augment(u, visited):
        nbrs = adj[u]
        while nbrs:
            low = nbrs & -nbrs
            v = low.bit_length() - 1
            nbrs ^= low
            if visited[v]:
                continue
            visited[v] = 1
            if partner[v] < 0 or augment(partner[v], visited):
                partner[v] = u
                return True
        return False

    for u in waiting:
        if augment(u, bytearray(n)):
            size += 1
    return size


def independence_number(adj, mask):
    """Alpha of the subgraph induced by mask, via complement clique."""
    # comp[v]: v itself plus its non-neighbours inside mask; a clique
    # in the complement grows by intersecting with comp rows.
    comp = [mask ^ row for row in adj]
    incumbent = 0
    passes = 4 if mask.bit_count() >= 28 else 1
    for mode in range(passes):
        pool = mask
        picked = 0
        while pool:
            if mode == 0:
                bit = pool & -pool
            elif mode == 1:
                bit = 1 << (pool.bit_length() - 1)
            elif mode == 2:
                high = pool >> 20
                bit = (high & -high) << 20 if high else pool & -pool
            else:
                low = pool & 1048575
                bit = 1 << (low.bit_length() - 1) if low else pool & -pool
            picked += 1
            pool &= comp[bit.bit_length() - 1] ^ bit
        incumbent = max(incumbent, picked)

    def search(depth, cand):
        nonlocal incumbent
        # Popcount prune first: colouring is the expensive bound.
        if cand.bit_count() <= incumbent - depth:
            return
        stack = []
        push = stack.append
        gap = incumbent - depth
        colour = 0
        uncoloured = cand
        while uncoloured:
            colour += 1
            # Grow one colour class: keep only original-graph
            # neighbours of each chosen vertex (a clique there).
            clique_pool = uncoloured
            if colour > gap:
                tag = colour << 6
                while clique_pool:
                    bit = clique_pool & -clique_pool
                    v = bit.bit_length() - 1
                    push(v + tag)
                    uncoloured ^= bit
                    clique_pool &= adj[v]
            else:
                while clique_pool:
                    bit = clique_pool & -clique_pool
                    v = bit.bit_length() - 1
                    uncoloured ^= bit
                    clique_pool &= adj[v]
        while stack:
            code = stack.pop()
            if depth + (code >> 6) <= incumbent:
                return
            v = code & 63
            bit = BIT[v]
            deeper = cand & comp[v] ^ bit
            if deeper:
                search(depth + 1, deeper)
            elif depth + 1 > incumbent:
                incumbent = depth + 1
            cand ^= bit

    search(0, mask)
    return incumbent


def cover_size(n, adj):
    alive = (1 << n) - 1
    peeled = 0
    degree = [row.bit_count() for row in adj]
    if degree and min(degree) <= 1:
        queue = [v for v in range(n) if degree[v] <= 1]
        queued = bytearray(n)
        for v in queue:
            queued[v] = 1
        head = 0
        while head < len(queue):
            v = queue[head]
            head += 1
            if not (alive >> v & 1) or degree[v] > 1:
                continue
            peeled += 1
            alive &= ~(1 << v)
            if degree[v] == 1:
                u = (adj[v] & alive).bit_length() - 1
                alive &= ~(1 << u)
                nbrs = adj[u] & alive
                while nbrs:
                    bit = nbrs & -nbrs
                    w = bit.bit_length() - 1
                    nbrs ^= bit
                    degree[w] -= 1
                    if degree[w] <= 1 and not queued[w]:
                        queued[w] = 1
                        queue.append(w)
        if not alive:
            return n - peeled
    total = 0
    rest = alive
    while rest:
        seed = (rest & -rest).bit_length() - 1
        component = 1 << seed
        frontier = component
        side_a = side_b = 0
        flip = 0
        bipartite = True
        while frontier:
            if flip:
                side_b |= frontier
            else:
                side_a |= frontier
            reach = 0
            scan = frontier
            while scan:
                bit = scan & -scan
                reach |= adj[bit.bit_length() - 1]
                scan ^= bit
            reach &= alive
            if bipartite and reach & (side_b if flip else side_a):
                bipartite = False
            frontier = reach & ~component
            component |= frontier
            flip ^= 1
            if not bipartite and component == alive:
                break
        rest &= ~component
        order = component.bit_count()
        if order <= 2:
            total += order - 1
        elif bipartite:
            smaller = side_a if side_a.bit_count() <= side_b.bit_count() else side_b
            total += matching_size(adj, smaller, n)
        else:
            total += order - independence_number(adj, component)
    return total + n - peeled - alive.bit_count()


def main():
    try:
        name = os.listdir("/input")[0]
        in_path = "/input/" + name
        out_path = "/output/" + name.rsplit(".", 1)[0] + ".out"
    except Exception:
        import sys
        in_path, out_path = sys.argv[1], sys.argv[2]
    with open(in_path, "rb") as handle:
        payload = handle.read()
    rows = payload.split(b"\n")
    if len(payload) > 24000:
        label = [str(i).encode() for i in range(40)]
        table = {label[u] + b" " + label[v]: (u, BIT[v], v, BIT[u])
                 for u in range(40) for v in range(40) if u != v}
    else:
        table = {}
    lookup = table.get
    memo = {}
    answers = []
    pos = 1
    for _ in range(int(rows[0])):
        head_a, head_b = rows[pos].split()
        n = int(head_a)
        m = int(head_b)
        pos += 1
        adj = [0] * n
        for row in rows[pos:pos + m]:
            entry = lookup(row)
            if entry is None:
                tok_u, tok_v = row.split()
                u = int(tok_u)
                v = int(tok_v)
                entry = (u, BIT[v], v, BIT[u])
                table[row] = entry
            u, bit_v, v, bit_u = entry
            adj[u] |= bit_v
            adj[v] |= bit_u
        pos += m
        if n >= 30:
            key = tuple(adj)
            answer = memo.get(key)
            if answer is None:
                answer = cover_size(n, adj)
                memo[key] = answer
        else:
            answer = cover_size(n, adj)
        answers.append(str(answer))
    with open(out_path, "w") as handle:
        handle.write("\n".join(answers) + "\n")
    os._exit(0)


if __name__ == "__main__":
    main()
