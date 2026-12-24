# SPDX-License-Identifier: MIT
"""Finite, offline MTC timestamped-group signaling planner (no network).

For a fixed policy/version, select safe preconfigured timestamp group IDs.
Inputs describe authenticated metadata completeness and separately validated
local subtree holdings. This module DOES NOT perform authentication.
"""
from dataclasses import dataclass
from functools import lru_cache
from itertools import count


@dataclass(frozen=True)
class Landmark:
    activation: int
    expiry: int
    weight: int
    held: bool

    def __post_init__(self):
        if self.activation < 0 or self.expiry <= self.activation or self.weight < 0:
            raise ValueError("landmark activation, expiry or weight")


@dataclass(frozen=True)
class CA:
    name: str
    complete: int
    landmarks: tuple[Landmark, ...]

    def __post_init__(self):
        if self.complete < -1:
            raise ValueError("invalid completeness horizon")


@dataclass(frozen=True)
class Group:
    name: str
    prefix: tuple[int, ...]  # base.V, with T yet to be appended
    children: tuple["Group", ...] = ()
    ca: CA | None = None

    def __post_init__(self):
        if (self.ca is None) == (not self.children):
            raise ValueError("exactly one of children or leaf CA is required")
        if not self.prefix or any(n < 0 for n in self.prefix):
            raise ValueError("OID arcs must be nonnegative and nonempty")


def arc(x):
    """DER base-128 representation of one nonnegative OID component."""
    if x < 0:
        raise ValueError("negative OID arc")
    digits = [x & 127]
    x >>= 7
    while x:
        digits.append((x & 127) | 128)
        x >>= 7
    return bytes(reversed(digits))


def wire_id(arcs):
    contents = b"".join(arc(x) for x in arcs)
    if not 1 <= len(contents) <= 32:
        raise ValueError("TrustAnchorID: contents length outside 1..32")
    return bytes([len(contents)]) + contents


def standalone(root):
    return wire_id(root.prefix)


def signal_cost(group, t):
    return len(wire_id(group.prefix + (t,)))


def active(ca, now):
    return tuple(lm for lm in ca.landmarks if lm.activation <= now < lm.expiry)


def safe_cutoff(ca, now):
    """Conservative latest timestamp justified by the inventory snapshot."""
    if now < 0 or ca.complete > now:
        raise ValueError("inconsistent current tick and completeness")
    cap = ca.complete
    for lm in active(ca, now):
        if lm.activation <= ca.complete and not lm.held:
            cap = min(cap, lm.activation - 1)
    return cap


def walk(group):
    yield group
    for child in group.children:
        yield from walk(child)


def members(group):
    return tuple(g.ca for g in walk(group) if g.ca is not None)


def caps(root, now):
    return {g.name: min(safe_cutoff(ca, now) for ca in members(g)) for g in walk(root)}


def candidates(group, cap):
    """Highest safe T of each feasible base-128 length class.

    T=0 belongs to the same one-byte class as T=127.
    """
    if cap < 0:
        return ()
    prefix_length = len(wire_id(group.prefix)) - 1
    out = []
    lower = 0
    for digits in range(1, 33 - prefix_length):
        upper = (1 << (7 * digits)) - 1
        if lower > cap:
            break
        out.append(min(cap, upper))
        if upper >= cap:
            break
        lower = upper + 1
    return tuple(out)


def hierarchy(cas):
    """Balanced, synthetic preconfigured hierarchy; example PEN 32473 only."""
    ids = count(1)
    def build(rows):
        i = next(ids)
        name = f"g{i}"
        p = (32473, 10, i, 1)  # documentation values, fixed version=1
        if len(rows) == 1:
            return Group(name, p, ca=rows[0])
        m = len(rows) // 2
        return Group(name, p, (build(rows[:m]), build(rows[m:])))
    if not cas:
        raise ValueError("no CA")
    return build(tuple(cas))


def check_structure(root):
    names, ca_names, prefixes = set(), set(), set()
    for g in walk(root):
        if g.name in names or g.prefix in prefixes:
            raise ValueError("groups must have distinct names and IDs")
        names.add(g.name)
        prefixes.add(g.prefix)
        wire_id(g.prefix)
        if g.ca:
            if g.ca.name in ca_names:
                raise ValueError("CA occurs at more than one leaf")
            ca_names.add(g.ca.name)
    # No generated group ID can be identical to the fallback or another
    # group ID (root fallback is also subject to actual catalog validation).
    for p in prefixes:
        for q in prefixes:
            if p != q and (p == q[:-1] or q == p[:-1]):
                raise ValueError("potential ambiguous group/fallback ID")


# For each exact byte cost and flag indicating all standalone coverage:
# (nonnegative integer reward, tuple of (group_name, timestamp)).
def add_state(out, byte_cost, all_standalone, score, selection):
    key = (byte_cost, all_standalone)
    previous = out.get(key)
    val = (score, selection)
    if previous is None or score > previous[0] or (
        score == previous[0] and selection < previous[1]
    ):
        out[key] = val


def prune(states):
    """Dominance within each standalone flag; preserves all <=B optima."""
    out = {}
    for flag in (False, True):
        best = -1
        for (cost, f), (reward, selection) in sorted(states.items()):
            if f == flag and reward > best:
                out[cost, f] = (reward, selection)
                best = reward
    return out


def optimize(root, now, max_bytes, allowed_groups=None):
    """Return exact frontier for incremental ID vector payload bytes.

    The frontier maps each feasible budget <=max_bytes to (weight,
    actual payload bytes, selected timestamp IDs, baseline bool).
    The 2-byte vector length and 4-byte TLS extension header are constant
    and intentionally outside the budget. No network side effects.
    """
    check_structure(root)
    if max_bytes < 0 or max_bytes > 65533:
        # RFC TLS extension_data has 16-bit length including vector length.
        raise ValueError("invalid incremental list-byte budget")
    byname = {g.name:g for g in walk(root)}
    cutoff = caps(root, now)
    choices = {g.name:(candidates(g, cutoff[g.name]) if allowed_groups is None
                      or g.name in allowed_groups else ()) for g in walk(root)}

    @lru_cache(None)
    def convolve(name, inherited):
        g = byname[name]
        if g.ca is not None:
            weight = sum(lm.weight for lm in active(g.ca, now)
                         if lm.held and lm.activation <= inherited)
            return {(0, inherited >= 0):(weight, ())}
        out = {(0, True):(0, ())}
        for child in g.children:
            merged = {}
            rhs = solve(child.name, inherited)
            for (c, f), (v, xs) in out.items():
                for (d, h), (w, ys) in rhs.items():
                    if c+d <= max_bytes:
                        add_state(merged, c+d, f and h, v+w, xs+ys)
            out = prune(merged)
        return out

    @lru_cache(None)
    def solve(name, inherited):
        g = byname[name]
        if inherited > cutoff[name]:
            raise ValueError("inherited signal exceeds safe cutoff")
        out = dict(convolve(name, inherited))
        for t in choices[name]:
            if t <= inherited:
                continue
            c = signal_cost(g, t)
            if c > max_bytes:
                continue
            for (d, f), (w, ys) in convolve(name, t).items():
                if c+d <= max_bytes:
                    add_state(out, c+d, f, w, ((name,t),)+ys)
        return prune(out)

    out = {}
    fallback = len(standalone(root))
    for (c, covered), (w, xs) in solve(root.name, -1).items():
        byte_cost = c + (0 if covered else fallback)
        if byte_cost > max_bytes:
            continue
        value = (w, byte_cost, xs, not covered)
        previous = out.get(byte_cost)
        if previous is None or w > previous[0] or (w == previous[0] and value[2:] < previous[2:]):
            out[byte_cost] = value
    frontier = {}
    best = None
    for b in range(max_bytes+1):
        value = out.get(b)
        if value is not None and (best is None or value[0] > best[0]):
            best = value
        if best is not None:
            frontier[b] = best
    return frontier


def evaluate(root, now, selected, baseline=None):
    """Expand group IDs into per-CA cutoffs and independently count reward.

    Raise for an unsafe or inconsistent signal. baseline=None means include
    the root's standalone-only group exactly if another CA lacks standalone.
    """
    check_structure(root)
    nodes = {g.name:g for g in walk(root)}
    member_map = {g.name:members(g) for g in walk(root)}
    expanded = {ca.name:-1 for ca in member_map[root.name]}
    enc = []
    seen = set()
    for name, t in selected:
        if name in seen or name not in nodes or not 0 <= t <= now:
            raise ValueError("invalid timestamp group selection")
        seen.add(name)
        enc.append(wire_id(nodes[name].prefix + (t,)))
        for ca in member_map[name]:
            if t > ca.complete:
                raise ValueError("incomplete metadata")
            if any(lm.activation <= t and not lm.held for lm in active(ca, now)):
                raise ValueError("missing currently active subtree")
            expanded[ca.name] = max(expanded[ca.name], t)
    required = any(t < 0 for t in expanded.values())
    if baseline is None:
        baseline = required
    if required and not baseline:
        raise ValueError("missing standalone CA support")
    if baseline:
        enc.append(standalone(root))
    payload = b"".join(enc)
    if len(payload) > 65533:
        raise ValueError("TLS extension_data size")
    weight = sum(lm.weight for ca in member_map[root.name]
                 for lm in active(ca, now) if lm.activation <= expanded[ca.name])
    return weight, len(payload), expanded, len(payload).to_bytes(2, "big") + payload


def eligibility(root, now):
    """Best safe-prefix coverage with no signaling byte constraint."""
    return sum(lm.weight for ca in members(root) for lm in active(ca, now)
               if lm.activation <= safe_cutoff(ca, now))
