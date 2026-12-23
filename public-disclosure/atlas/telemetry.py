# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run python3 telemetry.py > telemetry-results.json. Python standard library.

A local, two-part telemetry format. Seven signed sensor samples accompany
one of sixteen device profiles. Four mode bits occupy positions 3,5,6,7 of
a seven-bit profile with even parity checks. A dispatcher sees only a fixed
descriptor and actual body length. The trusted reader also sees the body.
Both parts are ordinary bytes. No mechanism enforcing that separation is
provided. Full access to these unencrypted bytes reveals the whole profile.

A slot-format reader starts from the announced template and toggles each
listed channel. One byte per position, ascending, numbered 1..7. Zero fills
unused slots. A second format uses one private packed profile byte instead.
The receiver needs no previous state. Sequence numbers and send times are
prescribed independently of profile. The model excludes all other fields,
processing costs and transport overhead. We exhaust finite ticket spaces
with equal weights and never expose the ticket index as a public field.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
from struct import Struct
from typing import NamedTuple


HEADER = Struct(">2sBBIBB")   # magic, version, codec, sequence, template, capacity
SAMPLES = Struct(">7h")       # seven signed 16-bit sensor readings
SLOTS, BITMAP = 1, 2
DATA_POS = (3, 5, 6, 7)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def code(profile):
    require(0 <= profile < 16, "profile must have four bits")
    flags = parity = 0
    for i, pos in enumerate(DATA_POS):
        if (profile >> i) & 1:
            flags |= 1 << (pos - 1)
            parity ^= pos
    for pos in (1, 2, 4):
        if parity & pos:
            flags |= 1 << (pos - 1)
    return flags


WORDS = tuple(map(code, range(16)))


class Record(NamedTuple):
    seq: int
    profile: int
    samples: tuple[int, ...]


class Frame(NamedTuple):
    descriptor: bytes
    body: bytes

    def visible(self):
        return self.descriptor, len(self.body)

    def size(self):
        return len(self.descriptor) + len(self.body)


def header(seq, codec, center, t):
    return HEADER.pack(b"TM", 1, codec, seq, center, t)


def encode(record, slot_plan=None):
    """None selects the fixed bitmap. Otherwise supply (template, capacity)."""
    word = code(record.profile)
    body = SAMPLES.pack(*record.samples)
    if slot_plan is None:
        return Frame(header(record.seq, BITMAP, 0, 1), body + bytes([word]))
    center, t = slot_plan
    require(center in WORDS and 0 <= t <= 7, "template or tier")
    changed = bytes(i + 1 for i in range(7) if (center ^ word) & (1 << i))
    require(len(changed) <= t, "too few toggle slots")
    return Frame(header(record.seq, SLOTS, center, t), body + changed.ljust(t, b"\0"))


def decode(frame):
    magic, version, codec, seq, center, t = HEADER.unpack(frame.descriptor)
    require((magic, version) == (b"TM", 1), "format")
    require(len(frame.body) == SAMPLES.size + t, "body length")
    suffix = frame.body[SAMPLES.size:]
    if codec == BITMAP:
        require((center, t) == (0, 1), "bitmap descriptor")
        word = suffix[0]
    else:
        require(codec == SLOTS and center in WORDS and t <= 7, "slot descriptor")
        word, prev = center, 0
        for pos in suffix:
            if pos == 0:
                prev = 8
            else:
                require(prev < pos <= 7, "noncanonical toggle sequence")
                word ^= 1 << (pos - 1)
                prev = pos
    profile = sum(((word >> (p - 1)) & 1) << i for i, p in enumerate(DATA_POS))
    require(code(profile) == word, "profile check bits")
    return Record(seq, profile, SAMPLES.unpack_from(frame.body))


def measure(record, plan):
    frame = encode(record, plan)
    require(decode(frame) == record, "round trip")
    return frame.visible(), frame.size()


def boundaries():
    """All legal profile/center/tier combinations at both sequence limits."""
    checks = 0
    for seq in (0, 2**32 - 1):
        for profile, word in enumerate(WORDS):
            record = Record(seq, profile, (-32768, -1234, -1, 0, 1, 1234, 32767))
            measure(record, None)
            checks += 1
            for center in WORDS:
                for t in range((center ^ word).bit_count(), 8):
                    measure(record, (center, t))
                    checks += 1
    return checks


def plans(policy, x, budget=None):
    """Real tickets for a word and simulator tickets independent of the word."""
    if policy == "mixed":
        # α = 16ε/15 up to saturation. The public codec byte is observed.
        require(budget is not None and 0 <= budget <= 1, "TV budget")
        a = min(F(1), F(16, 15) * budget)
        direct = a.numerator
        packed = a.denominator - direct
        actual = [(x, 0)] * direct + [None] * packed
        simulated = [(y, 0) for y in WORDS] * direct + [None] * (16 * packed)
        return actual, simulated
    if policy == "private_bitmap":
        return [None], None
    if policy == "public_profile":
        return [(x, 0)], None
    if policy == "raw_distance":
        return [(0, x.bit_count())], None
    if policy == "fixed_seven":
        return [(0, 7)], None
    long = [(y, 4) for y in WORDS]
    valid = [(y, t) for y, t in long if (x ^ y).bit_count() <= t]
    if policy == "balanced_1_16":
        return valid + [(x, 0)], long
    if policy == "balanced_1_32":
        full = [(y, 7) for y in WORDS]
        return valid + full + [(x, 0)], long + full
    if policy == "balanced_1_8":
        middle = [(y, 3) for y in WORDS]
        near = [(y, t) for y, t in middle if (x ^ y).bit_count() <= t]
        return near + valid * 6 + [(x, 0)] * 14, middle + long * 6
    raise ValueError(policy)


def histories(tickets, r, reuse):
    if reuse:
        return ((plan,) * r for plan in tickets)
    return product(tickets, repeat=r)


def average_bound(columns, n):
    """Lower bound on worst TV by the best uniform-prior average TV.

    For a simulator allocating u/n mass to observation m, its overlap
    summed across profiles in ticket units is sum_x min(count[x,m], u).
    Each unit interval has slope equal to the number of counts reaching
    that level. Fill the n largest slopes, possible by concavity. This
    calculation uses the measured histograms and permits arbitrary Q.
    """
    slopes = Counter()
    for counts in columns.values():
        last, active = 0, len(counts)
        for level, multiplicity in sorted(Counter(counts).items()):
            slopes[active] += level - last
            active -= multiplicity
            last = level
    left, common = n, 0
    for slope in sorted(slopes, reverse=True):
        used = min(left, slopes[slope])
        common += used * slope
        left -= used
    require(left == 0, "insufficient observed support")
    return 1 - F(common, n * len(WORDS))


def ideal_public(seq, plan):
    if plan is None:
        return header(seq, BITMAP, 0, 1), SAMPLES.size + 1
    y, t = plan
    return header(seq, SLOTS, y, t), SAMPLES.size + t


def experiment(policy, r=1, reuse=False, budget=None):
    rows, lengths, totals = [], Counter(), Counter()
    for profile, word in enumerate(WORDS):
        real, simulated = plans(policy, word, budget)
        records = [Record(i, profile, tuple(2000 + 10*k - profile + i for k in range(7)))
                   for i in range(1, r+1)]
        row = Counter()
        for history in histories(real, r, reuse):
            observation, size = [], 0
            for record, plan in zip(records, history, strict=True):
                public, count = measure(record, plan)
                observation.append(public)
                size += count
                lengths[count] += 1
            row[tuple(observation)] += 1
            totals[size] += 1
        rows.append(row)

    n = rows[0].total()
    require(all(row.total() == n for row in rows), "ticket counts")
    columns = defaultdict(list)
    for row in rows:
        for m, count in row.items():
            columns[m].append(count)
    if simulated is None:
        # For k distinct deterministic outputs, any simulator leaves at
        # least one output with mass <= 1/k. The uniform law is optimal.
        require(all(len(row) == 1 for row in rows), "deterministic baseline")
        q = Counter(columns.keys())
        lower = 1 - F(1, len(q))
    else:
        # The ideal observer needs only a descriptor and length. No body
        # is generated or postulated for simulated public messages.
        q = Counter(tuple(ideal_public(i, plan)
                          for i, plan in enumerate(history, 1))
                    for history in histories(simulated, r, reuse))
        lower = average_bound(columns, n)
    nq = q.total()
    tv = max(1 - F(sum(min(count*nq, q[m]*n) for m, count in row.items()), n*nq)
             for row in rows)
    require(tv == lower, "simulator misses measured optimality bound")
    correct = F(sum(max(c) for c in columns.values()), n * len(rows))
    mean = F(sum(k*v for k, v in lengths.items()), lengths.total())
    return dict(policy=policy, frames_per_history=r, reuse_ticket=reuse,
                histories_per_profile=n, observed_public_histories=len(columns),
                round_trips=lengths.total(), frame_bytes_histogram=dict(sorted(lengths.items())),
                history_bytes_histogram=dict(sorted(totals.items())),
                mean_bytes_per_frame=str(mean), radius=str(tv),
                uniform_profile_guess_success=str(correct))


def main():
    require(len(set(WORDS)) == 16 and HEADER.size == 10 and SAMPLES.size == 14, "format")
    cases = [
        ("fixed_seven", 31, 0), ("raw_distance", F(55, 2), F(3, 4)),
        ("public_profile", 24, F(15, 16)), ("balanced_1_32", F(235, 8), F(1, 32)),
        ("balanced_1_16", F(111, 4), F(1, 16)), ("balanced_1_8", F(192, 7), F(1, 8)),
        ("private_bitmap", 25, 0)]
    single = []
    for name, mean, radius in cases:
        row = experiment(name)
        require(F(row["mean_bytes_per_frame"]) == mean and F(row["radius"]) == radius, name)
        single.append(row)
    repeated = [experiment("balanced_1_16", 3, reuse=True), experiment("balanced_1_16", 3),
                experiment("private_bitmap", 3)]
    for row, radius in zip(repeated, (F(1, 16), 1 - F(15, 16)**3, F(0)), strict=True):
        require(F(row["radius"]) == radius and
                F(row["uniform_profile_guess_success"]) == radius + F(1, 16), "sequence")
    mixed = []
    for eps in (F(0), F(1, 32), F(1, 16), F(1, 8), F(1, 4), F(1, 2), F(15, 16)):
        row = experiment("mixed", budget=eps)
        direct = F(row["frame_bytes_histogram"].get(24, 0), row["round_trips"])
        require(direct == 16 * eps / 15 and F(row["mean_bytes_per_frame"]) == 25 - direct
                and F(row["radius"]) == eps
                and F(row["uniform_profile_guess_success"]) == F(1, 16) + eps,
                "mixed codec measurement")
        mixed.append(dict(budget=str(eps), public_profile_probability=str(direct), **row))
    checks = boundaries()
    print(json.dumps(dict(
        scope="Local synthetic records. Only descriptor and actual body length visible. No access enforcement.",
        repetitions="Three sequential records, one unchanged profile, changing samples, ticket index private.",
        descriptor_bytes=HEADER.size, fixed_sample_bytes=SAMPLES.size,
        profile_words=WORDS, boundary_round_trips=checks,
        all_round_trips=checks + sum(row["round_trips"] for row in single + repeated + mixed),
        single=single, repeated=repeated, mixed=mixed), indent=2))


if __name__ == "__main__":
    main()
