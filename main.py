"""Exact minimum set cover, least CPU.

Method: branch and bound from above. Subsets are bitmasks; empty,
duplicate and dominated subsets are dropped. Deterministic greedy variants
(plain gain, rarity-weighted, perturbed rarity) with redundant-subset
elimination give an incumbent cover. Depth-first search then looks only
for strictly smaller covers: forced moves for elements in a single allowed
subset, branching on the uncovered element with the fewest allowed subsets
(largest gain first, each tried subset banned in its sibling branches),
pruning by lower bounds -- a greedy packing of elements no subset covers
two of, and dual weights from a generalized packing (best prefix P with
max per-subset load L gives feasible weights 1/L on P) -- and by a
visited-state memo. When the search ends, the incumbent is the exact
optimum; -1 when the subsets do not cover the universe.

I/O: graders give /input/<id>.in and read /output/<id>.out (grade-local
passes MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR); with no input file, fall
back to stdin/stdout as the brief describes.
"""
import os
import sys
from sys import setrecursionlimit

setrecursionlimit(10000)


class Solver:
    def __init__(self, U, masks):
        self.U = U
        self.full = (1 << U) - 1
        uniq = list({m for m in masks if m})
        union = 0
        for m in uniq:
            union |= m
        self.feasible = union == self.full
        uniq.sort(key=int.bit_count, reverse=True)
        sets = []
        for m in uniq:
            if not any(m & ~s == 0 for s in sets):
                sets.append(m)
        self.sets = sets
        self.max_size = sets[0].bit_count() if sets else 0
        self.elem_setmask = [0] * U
        self.elem_sets = [[] for _ in range(U)]
        for i, s in enumerate(sets):
            m = s
            while m:
                b = m & -m
                e = b.bit_length() - 1
                self.elem_setmask[e] |= 1 << i
                self.elem_sets[e].append(i)
                m ^= b
        self.degree = [len(x) for x in self.elem_sets]
        self.cover_union = []
        for e in range(U):
            u = 0
            for i in self.elem_sets[e]:
                u |= sets[i]
            self.cover_union.append(u)
        self.pack_order = sorted(range(U), key=lambda e: self.degree[e])
        self.best = 10 ** 9
        self.visited = {}
        self.tables = []

    def packing(self, uncovered, cap):
        blocked = 0
        count = 0
        for e in self.pack_order:
            bit = 1 << e
            if uncovered & bit and not blocked & bit:
                count += 1
                if count > cap:
                    return count
                blocked |= self.cover_union[e]
        return count

    def build_weights(self):
        """Generalized-packing dual weights, two greedy variants, stored
        as byte-chunk lookup tables."""
        U, sets = self.U, self.sets
        for mode in (0, 1):
            load = [0] * len(sets)
            inrem = [True] * U
            chosen = []
            best = 0.0
            best_p = None
            for _ in range(U):
                be = -1
                bk = None
                for e in range(U):
                    if not inrem[e]:
                        continue
                    mx = 0
                    sm = 0
                    for i in self.elem_sets[e]:
                        l = load[i] + 1
                        if l > mx:
                            mx = l
                        sm += l * l
                    key = (mx, sm, e) if mode == 0 else (sm, mx, e)
                    if bk is None or key < bk:
                        bk = key
                        be = e
                inrem[be] = False
                chosen.append(be)
                for i in self.elem_sets[be]:
                    load[i] += 1
                bound = len(chosen) / max(load)
                if bound > best:
                    best = bound
                    best_p = (list(chosen), max(load))
            P, L = best_p
            w = [0.0] * U
            for e in P:
                w[e] = 1.0 / L
            tabs = []
            for chunk in range((U + 7) // 8):
                tab = [0.0] * 256
                for v in range(1, 256):
                    bb = v & -v
                    e = chunk * 8 + bb.bit_length() - 1
                    tab[v] = tab[v ^ bb] + (w[e] if e < U else 0.0)
                tabs.append(tab)
            self.tables.append(tabs)

    def wbound(self, mask):
        best = 0.0
        for tabs in self.tables:
            s = 0.0
            mm = mask
            i = 0
            while mm:
                s += tabs[i][mm & 255]
                mm >>= 8
                i += 1
            if s > best:
                best = s
        return best

    def greedy(self, weight):
        uncovered = self.full
        chosen = []
        while uncovered:
            best_i = -1
            best_score = -1.0
            for i, s in enumerate(self.sets):
                gain = s & uncovered
                if not gain:
                    continue
                score = 0.0
                g = gain
                while g:
                    b = g & -g
                    score += weight[b.bit_length() - 1]
                    g ^= b
                if score > best_score:
                    best_score = score
                    best_i = i
            chosen.append(best_i)
            uncovered &= ~self.sets[best_i]
        for i in sorted(chosen, key=lambda j: self.sets[j].bit_count()):
            rest = 0
            for j in chosen:
                if j != i:
                    rest |= self.sets[j]
            if rest == self.full:
                chosen.remove(i)
        return len(chosen)

    def incumbent(self):
        U = self.U
        variants = [
            [1.0] * U,
            [1.0 / self.degree[e] for e in range(U)],
        ]
        seed = 987654321
        for _ in range(4):
            w = []
            for e in range(U):
                seed = (seed * 1103515245 + 12345) & 0x7FFFFFFF
                w.append((0.7 + 0.6 * (seed / 0x7FFFFFFF)) / self.degree[e])
            variants.append(w)
        self.best = min(self.greedy(w) for w in variants)

    def search(self, uncovered, banned, depth):
        sets = self.sets
        while True:
            if not uncovered:
                if depth < self.best:
                    self.best = depth
                return
            room = self.best - depth  # subsets we may still spend
            if room <= 1:
                return
            if uncovered.bit_count() > (room - 1) * self.max_size:
                return
            if self.wbound(uncovered) > room - 1 + 1e-9:
                return
            if self.packing(uncovered, room - 1) > room - 1:
                return
            d_best = 10 ** 9
            allowed_best = 0
            m = uncovered
            while m:
                b = m & -m
                e = b.bit_length() - 1
                allowed = self.elem_setmask[e] & ~banned
                d = allowed.bit_count()
                if d == 0:
                    return
                if d < d_best:
                    d_best = d
                    allowed_best = allowed
                    if d == 1:
                        break
                m ^= b
            if d_best == 1:
                i = (allowed_best & -allowed_best).bit_length() - 1
                uncovered &= ~sets[i]
                depth += 1
                continue
            break
        key = (uncovered, banned)
        prev = self.visited.get(key)
        if prev is not None and prev <= depth:
            return
        self.visited[key] = depth
        cands = []
        a = allowed_best
        while a:
            b = a & -a
            cands.append(b.bit_length() - 1)
            a ^= b
        cands.sort(key=lambda i: (sets[i] & uncovered).bit_count(),
                   reverse=True)
        ban = banned
        for i in cands:
            self.search(uncovered & ~sets[i], ban, depth + 1)
            ban |= 1 << i

    def solve(self):
        if not self.sets or not self.feasible:
            return -1
        if self.max_size == self.U:
            return 1
        self.build_weights()
        self.incumbent()
        lb = -(-self.U // self.max_size)
        wb = self.wbound(self.full)
        ceil_wb = int(wb + 1 - 1e-9) if wb % 1 else int(wb)
        if ceil_wb > lb:
            lb = ceil_wb
        p = self.packing(self.full, self.best)
        if p > lb:
            lb = p
        if lb < self.best:
            self.search(self.full, 0, 0)
        return self.best


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        U, M = nums[pos], nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        out.append(str(Solver(U, masks).solve()))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
