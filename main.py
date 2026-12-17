# SPDX-License-Identifier: MIT
"""Futoshiki batch solver.

Each cell's candidates are a bitmask (bit v-1 set means value v is still
possible).  A work queue propagates every shrinkage: a singleton value is
removed from its row and column, and an inequality a < b trims a to values
below b's maximum and b to values above a's minimum, so bounds travel
through empty cells along inequality chains.  After the queue drains,
hidden singles in rows/columns are placed; then search branches on the
cell with the fewest remaining candidates (MRV), copying the mask list.
"""
import os
import sys

# Per-size caches: peer lists and row/column units.
_PEERS = {}
_UNITS = {}


def _layout(n):
    peers = _PEERS.get(n)
    if peers is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + j for j in range(n) if j != c]
                ps += [i * n + c for i in range(n) if i != r]
                peers.append(ps)
        units = [[r * n + j for j in range(n)] for r in range(n)]
        units += [[i * n + c for i in range(n)] for c in range(n)]
        _PEERS[n] = peers
        _UNITS[n] = units
    return peers, _UNITS[n]


def _propagate(dom, stack, peers, greater, smaller, full):
    """Drain the queue of shrunk cells.  Return False on contradiction."""
    inq = bytearray(len(dom))
    for i in stack:
        inq[i] = 1
    while stack:
        i = stack.pop()
        inq[i] = 0
        m = dom[i]
        if m & (m - 1) == 0:  # singleton: value leaves row and column
            keep = full ^ m
            for p in peers[i]:
                pm = dom[p]
                if pm & m:
                    pm &= keep
                    if not pm:
                        return False
                    dom[p] = pm
                    if not inq[p]:
                        inq[p] = 1
                        stack.append(p)
        # i < j: j must exceed i's minimum.
        low = (m & -m).bit_length()  # smallest candidate value of i
        if low > 1:
            keep = full ^ ((1 << low) - 1)
            for j in greater[i]:
                jm = dom[j]
                if jm & ~keep:
                    jm &= keep
                    if not jm:
                        return False
                    dom[j] = jm
                    if not inq[j]:
                        inq[j] = 1
                        stack.append(j)
        # j < i: j must stay below i's maximum.
        high = m.bit_length()  # largest candidate value of i
        if high:
            keep = (1 << (high - 1)) - 1
            for j in smaller[i]:
                jm = dom[j]
                if jm & ~keep:
                    jm &= keep
                    if not jm:
                        return False
                    dom[j] = jm
                    if not inq[j]:
                        inq[j] = 1
                        stack.append(j)
    return True


def _hidden_singles(dom, units, peers, greater, smaller, full):
    """Place values that fit in only one cell of a row/column.

    Returns False on contradiction, True when no more can be placed
    (propagation included), after applying every round found.
    """
    while True:
        stack = []
        for unit in units:
            once = 0
            twice = 0
            placed = 0
            for i in unit:
                m = dom[i]
                twice |= once & m
                once |= m
                if m & (m - 1) == 0:
                    placed |= m
            hidden = once & ~twice & ~placed
            while hidden:
                bit = hidden & -hidden
                hidden ^= bit
                for i in unit:
                    if dom[i] & bit:
                        if dom[i] != bit:
                            dom[i] = bit
                            stack.append(i)
                        break
                else:
                    return False
            if once != full:
                return False  # some value fits nowhere in this unit
        if not stack:
            return True
        if not _propagate(dom, stack, peers, greater, smaller, full):
            return False


def _search(dom, peers, units, greater, smaller, full):
    """Return a solved mask list, or None.  dom is already propagated."""
    # MRV: branch on the undecided cell with fewest candidates.
    best = -1
    best_m = 0
    best_k = 99
    for i, m in enumerate(dom):
        k = m.bit_count()
        if 1 < k < best_k:
            best = i
            best_m = m
            best_k = k
            if k == 2:
                break
    if best < 0:
        return dom
    m = best_m
    while m:
        bit = m & -m
        m ^= bit
        child = dom[:]
        child[best] = bit
        if _propagate(child, [best], peers, greater, smaller, full) and \
                _hidden_singles(child, units, peers, greater, smaller, full):
            got = _search(child, peers, units, greater, smaller, full)
            if got is not None:
                return got
    return None


def solve(n, givens, ineqs):
    """givens: flat list of N*N ints (0 = empty); ineqs: (a, b) index pairs
    meaning cell a < cell b.  Returns the flat solved grid."""
    peers, units = _layout(n)
    full = (1 << n) - 1
    greater = [[] for _ in range(n * n)]
    smaller = [[] for _ in range(n * n)]
    for a, b in ineqs:
        greater[a].append(b)
        smaller[b].append(a)
    dom = [full] * (n * n)
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
    # Enqueue every cell so inequality bounds propagate from the start,
    # even where no given anchors the chain.
    if not _propagate(dom, list(range(n * n)), peers, greater, smaller, full):
        return None
    if not _hidden_singles(dom, units, peers, greater, smaller, full):
        return None
    dom = _search(dom, peers, units, greater, smaller, full)
    return [m.bit_length() for m in dom]


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        ineqs = []
        for _ in range(k):
            ineqs.append((nums[pos] * n + nums[pos + 1],
                          nums[pos + 2] * n + nums[pos + 3]))
            pos += 4
        grid = solve(n, givens, ineqs)
        for r in range(n):
            out.append(' '.join(map(str, grid[r * n:(r + 1) * n])))
    return '\n'.join(out) + '\n'


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith('.in'):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Hand-run sample mode: stdin -> stdout.
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), 'rb') as fh:
        data = fh.read()
    result = run(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as fh:
        fh.write(result)


if __name__ == '__main__':
    main()
