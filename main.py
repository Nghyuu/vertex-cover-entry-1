import os


def greedy_cover(adj, mask):
    """Upper bound on min vertex cover of the subgraph induced by mask."""
    # Greedy by maximum degree.
    m = mask
    cnt = 0
    while m:
        best_v = -1
        best_d = 0
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & m).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        cnt += 1
        m ^= 1 << best_v
    best = cnt
    # Complement of a greedy (min-degree) maximal independent set.
    m = mask
    mis = 0
    while m:
        best_v = -1
        best_d = 100
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & m).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
        mis += 1
        m &= ~((1 << best_v) | adj[best_v])
    cand = mask.bit_count() - mis
    if cand < best:
        best = cand
    return best


def solve_cover_branch(adj, mask):
    """Exact min vertex cover by branch-and-bound (good on sparse graphs)."""
    best = greedy_cover(adj, mask)
    seen = {}
    stack = [(mask, 0)]
    while stack:
        mask, cur = stack.pop()
        max_v = -1
        # Reductions: drop isolated vertices; a leaf's neighbour can be
        # forced into some optimal cover.
        while mask:
            isolated = 0
            leaf = -1
            leaf_parent = -1
            max_v = -1
            max_d = -1
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                dm = adj[v] & mask
                d = dm.bit_count()
                if d == 0:
                    isolated |= lsb
                elif d == 1 and leaf < 0:
                    leaf = v
                    leaf_parent = dm.bit_length() - 1
                if d > max_d:
                    max_d = d
                    max_v = v
            if isolated:
                mask &= ~isolated
                continue
            if leaf >= 0:
                cur += 1
                if cur >= best:
                    mask = 0
                    break
                mask &= ~((1 << leaf_parent) | (1 << leaf))
                continue
            break
        if not mask:
            if cur < best:
                best = cur
            continue
        if cur >= best:
            continue
        # Lower bound: size of a greedy maximal matching.
        unmatched = mask
        lb = 0
        limit = best - cur
        while unmatched:
            lsb = unmatched & -unmatched
            v = lsb.bit_length() - 1
            neigh = adj[v] & unmatched
            if neigh:
                lb += 1
                if lb >= limit:
                    break
                unmatched &= ~(lsb | (neigh & -neigh))
            else:
                unmatched ^= lsb
        if cur + lb >= best:
            continue
        prev = seen.get(mask)
        if prev is not None and prev <= cur:
            continue
        seen[mask] = cur
        neigh = adj[max_v] & mask
        # Exclude max_v: all its neighbours must enter the cover.
        stack.append((mask & ~((1 << max_v) | neigh), cur + neigh.bit_count()))
        # Include max_v (explored first).
        stack.append((mask ^ (1 << max_v), cur + 1))
    return best


def solve_bbmc(adj, mask):
    """Exact min vertex cover via max independent set = max clique of the
    complement graph, bit-parallel (BBMC-style) colouring branch-and-bound."""
    n = mask.bit_count()
    # Complement adjacency restricted to mask, including the vertex itself
    # (so colouring can clear a vertex and its complement-neighbours with
    # a single AND).
    adjc = [0] * len(adj)
    degree = [0] * len(adj)
    verts = []
    mm = mask
    while mm:
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        mm ^= lsb
        verts.append(v)
        adjc[v] = mask & ~adj[v]
        degree[v] = (adj[v] & mask).bit_count()
    # Initial lower bound on alpha: greedy independent set taking vertices
    # in increasing degree order.
    verts.sort(key=degree.__getitem__)
    blocked = 0
    best = 0
    for v in verts:
        if not (blocked >> v) & 1:
            best += 1
            blocked |= adj[v] | (1 << v)

    def expand(depth, p, pre=None):
        nonlocal best
        if pre is None:
            # Greedy colouring of the complement graph on candidate set p:
            # vertices sharing a colour form a clique in the original
            # graph, so depth + colour bounds any independent set here.
            order = []
            colors = []
            append_v = order.append
            append_c = colors.append
            pp = p
            color = 0
            while pp:
                color += 1
                q = pp
                while q:
                    lsb = q & -q
                    v = lsb.bit_length() - 1
                    append_v(v)
                    append_c(color)
                    pp &= ~lsb
                    q &= ~adjc[v]
        else:
            order, colors = pre
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            new = p & adjc[v] & ~(1 << v)
            if new:
                expand(depth + 1, new)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~(1 << v)

    # Colour once at the root; if the greedy bound already matches the
    # greedy independent set, no search is needed at all.
    order = []
    colors = []
    pp = mask
    color = 0
    while pp:
        color += 1
        q = pp
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            order.append(v)
            colors.append(color)
            pp &= ~lsb
            q &= ~adjc[v]
    if color > best:
        expand(0, mask, (order, colors))
    return n - best


def matching_size(adj, left_mask, right_mask):
    """Maximum bipartite matching (Kuhn's algorithm); by Koenig's theorem
    its size is the min vertex cover of a bipartite component."""
    match_r = [-1] * len(adj)

    def try_augment(u, seen):
        mm = adj[u] & right_mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if seen[v]:
                continue
            seen[v] = True
            if match_r[v] < 0 or try_augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    left = []
    mm = left_mask
    while mm:
        lsb = mm & -mm
        left.append(lsb.bit_length() - 1)
        mm ^= lsb
    left.sort(key=lambda v: (adj[v] & right_mask).bit_count())
    result = 0
    for u in left:
        if try_augment(u, [False] * len(adj)):
            result += 1
    return result


def solve_graph(adj, n):
    remaining = (1 << n) - 1
    total = 0
    while remaining:
        # Discover one component, 2-colouring it on the way.
        seed = remaining & -remaining
        comp = seed
        color_a = seed
        color_b = 0
        frontier = seed
        frontier_is_a = True
        bipartite = True
        while frontier:
            nbrs = 0
            mm = frontier
            while mm:
                lsb = mm & -mm
                nbrs |= adj[lsb.bit_length() - 1]
                mm ^= lsb
            if bipartite and nbrs & (color_a if frontier_is_a else color_b):
                bipartite = False
            nxt = nbrs & remaining & ~comp
            if bipartite:
                if frontier_is_a:
                    color_b |= nxt
                else:
                    color_a |= nxt
            comp |= nxt
            frontier = nxt
            frontier_is_a = not frontier_is_a
        remaining &= ~comp
        if comp & (comp - 1) == 0:
            continue  # isolated vertex: contributes 0
        if bipartite:
            if color_a.bit_count() <= color_b.bit_count():
                total += matching_size(adj, color_a, color_b)
            else:
                total += matching_size(adj, color_b, color_a)
            continue
        deg_sum = 0
        mm = comp
        while mm:
            lsb = mm & -mm
            deg_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
            mm ^= lsb
        # Very sparse non-bipartite components (tree-like) suit the
        # leaf-reduction cover branching; everything else goes to BBMC.
        if 2 * deg_sum <= 5 * comp.bit_count():
            total += solve_cover_branch(adj, comp)
        else:
            total += solve_bbmc(adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    answers = []
    if nums:
        idx = 1
        for _ in range(nums[0]):
            n = nums[idx]
            m = nums[idx + 1]
            idx += 2
            adj = [0] * n
            for _ in range(m):
                u = nums[idx]
                v = nums[idx + 1]
                idx += 2
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            answers.append(str(solve_graph(adj, n)))
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    stem = name.rsplit(".", 1)[0]
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w") as f:
        f.write("\n".join(answers) + "\n")
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
