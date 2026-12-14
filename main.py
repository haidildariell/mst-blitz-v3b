"""Minimum spanning tree solver.

Input format: first line ``n m``, then ``m`` lines ``u v w`` with
0-based vertices and weights in ``[0, 2**62 - 1]``.
Output: exact total weight of a minimum spanning tree, or ``-1``
when the graph is disconnected.

Strategy, tuned for the smallest CPU time:
  * Parse in one C-level pass: separators become commas and the
    stdlib JSON scanner reads every integer at once.  A length
    check guards the fast path; anything unusual (repeated
    separators, tabs in odd places, blank lines) falls back to a
    plain split/map parse, so correctness never depends on the
    exact whitespace layout.
  * A tree-shaped input (m == n - 1) or all-equal weights:
    connectivity alone decides the answer, no sorting at all.
  * Dense graphs (m > 48n, so n is small): take only the
    lightest 4n edges with a heap selection instead of a full
    sort; if that leaves several components, contract them and
    keep only the lightest edge between each pair of
    components, then finish Kruskal on that smaller set.
  * Small weights (max <= 64): bucket edges by weight instead
    of sorting.
  * Otherwise Kruskal over edges packed into single integers
    ``(w << 32) | (u << 16) | v`` -- sorting plain ints is far
    cheaper than sorting tuples, and the weight falls out of
    the high bits.  Union-find uses a same-parent quick
    reject, union by size and path halving, and stops as soon
    as n - 1 edges are taken.
"""

import heapq
import json
import os
import sys

# Byte translation table: every ASCII whitespace byte becomes a
# comma, everything else is left untouched.
_SEP_TABLE = bytes(
    44 if byte in (9, 10, 11, 12, 13, 32) else byte for byte in range(256)
)


def parse_ints(data):
    """Return every integer in ``data`` as a list of ints."""
    stripped = data.strip()
    if not stripped:
        return []
    try:
        values = json.loads(b"[" + stripped.translate(_SEP_TABLE) + b"]")
    except ValueError:
        return list(map(int, stripped.split()))
    if len(values) >= 2:
        expected = 2 + 3 * values[1]
        if len(values) != expected:
            return list(map(int, stripped.split()))
    return values


def kruskal(n, edges, parent, size, need):
    """Run Kruskal over pre-sorted packed-integer edges.

    Each edge is ``(w << 32) | (u << 16) | v`` so plain integer
    order is weight order.  ``parent``/``size`` hold the current
    union-find state and ``need`` is how many more edges a
    spanning forest requires.  Returns (total_weight, taken).
    """
    total = 0
    taken = 0
    for edge in edges:
        u = (edge >> 16) & 65535
        v = edge & 65535
        if parent[u] == parent[v]:
            # Same immediate parent means already connected;
            # this also rejects every self-loop, since then
            # both sides read the very same slot.
            continue
        # Find roots with path halving.
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        total += edge >> 32
        taken += 1
        if taken == need:
            break
    return total, taken


def count_unions(n, us, vs):
    """Union every (u, v) pair; return how many unions merged.

    Used when edge order cannot matter: a tree-shaped input or
    all-equal weights.  Stops early once the graph is connected.
    """
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    taken = 0
    for u, v in zip(us, vs):
        if parent[u] == parent[v]:
            continue
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        taken += 1
        if taken == need:
            break
    return taken


def solve_values(values):
    """Compute the MST total from the flat parsed integers."""
    if len(values) < 2:
        return -1
    n = values[0]
    m = values[1]
    if n <= 1:
        return 0
    if m < n - 1:
        return -1

    us = values[2::3]
    vs = values[3::3]
    ws = values[4::3]
    # Defensive trim if the input carried extra numbers.
    if len(ws) > m:
        us = us[:m]
        vs = vs[:m]
        ws = ws[:m]

    need = n - 1
    if m == need:
        # Exactly enough edges for a tree: either they already
        # form one (answer is their total) or some component is
        # cut off.  Edge order cannot change either outcome.
        if count_unions(n, us, vs) < need:
            return -1
        return sum(ws)

    w_min = min(ws)
    w_max = max(ws)

    if w_min == w_max:
        # Every edge weighs the same: any spanning tree costs
        # need * w_min, so only connectivity matters and the
        # edges need no ordering at all.
        if count_unions(n, us, vs) < need:
            return -1
        return need * w_min

    parent = list(range(n))
    size = [1] * n

    if w_max <= 64:
        # Bucket by weight: counting order beats a comparison
        # sort when the weight range is this small.
        buckets = [[] for _ in range(w_max + 1)]
        for u, v, w in zip(us, vs, ws):
            if u != v:
                buckets[w].append((w << 32) | (u << 16) | v)
        total = 0
        taken = 0
        for bucket in buckets:
            if not bucket:
                continue
            part, got = kruskal(n, bucket, parent, size, need - taken)
            total += part
            taken += got
            if taken == need:
                break
        if taken < need:
            return -1
        return total

    edges = [(w << 32) | (u << 16) | v for w, u, v in zip(ws, us, vs)]

    if m > 48 * n:
        # Dense graph, small n.  The lightest 4n edges usually
        # already connect everything; selecting them with a
        # heap avoids sorting all m edges, and scanning the
        # rest would mostly hit same-component rejects.
        head = heapq.nsmallest(4 * n, edges)
        total, taken = kruskal(n, head, parent, size, need)
        if taken == need:
            return total
        # Contract the components found so far and keep only
        # the lightest edge between each pair of components.
        # Any heavier parallel edge can never belong to a
        # minimum spanning tree, so this stays exact even for
        # adversarial dense inputs where the head fell short.
        comp = {}
        root_of = [0] * n
        for vertex in range(n):
            root = vertex
            while parent[root] != root:
                parent[root] = parent[parent[root]]
                root = parent[root]
            root_of[vertex] = root
            if root not in comp:
                comp[root] = len(comp)
        best = {}
        for edge in edges:
            cu = comp[root_of[(edge >> 16) & 65535]]
            cv = comp[root_of[edge & 65535]]
            if cu == cv:
                continue
            if cu > cv:
                cu, cv = cv, cu
            key = (cu << 32) | cv
            old = best.get(key)
            if old is None or edge < old:
                best[key] = edge
        rest = sorted(best.values())
        part, got = kruskal(n, rest, parent, size, need - taken)
        total += part
        taken += got
        if taken < need:
            return -1
        return total

    edges.sort()
    total, taken = kruskal(n, edges, parent, size, need)
    if taken < need:
        return -1
    return total


def solve_bytes(data):
    return solve_values(parse_ints(data))


def write_answer(path, answer):
    directory = os.path.dirname(path)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, "w") as handle:
        handle.write(str(answer))
        handle.write("\n")
    try:
        os.chmod(path, 0o644)
    except OSError:
        pass


def main(argv):
    if len(argv) >= 3:
        with open(argv[1], "rb") as handle:
            data = handle.read()
        write_answer(argv[2], solve_bytes(data))
        return 0

    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = sorted(os.listdir(input_dir))
    except OSError:
        names = []
    inputs = [
        name
        for name in names
        if os.path.isfile(os.path.join(input_dir, name))
    ]
    if inputs:
        for name in inputs:
            with open(os.path.join(input_dir, name), "rb") as handle:
                data = handle.read()
            stem = name[:-3] if name.endswith(".in") else name
            write_answer(
                os.path.join(output_dir, stem + ".out"), solve_bytes(data)
            )
        return 0

    data = sys.stdin.buffer.read()
    sys.stdout.write(str(solve_bytes(data)))
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
