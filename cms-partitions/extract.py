"""Generate or check a recipient-count histogram from a pinned numeric input."""
# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import sys

HASHES = {
    "enron": "9f579d7c1c4a3f5db33e663525f2c271d794799a8900b3cd79f7f00d29b046f7",
    "eu": "1835c94dc6685dcf2a614a1b6a0275b323dd4002f7aa111fbe9f76db8864391f",
}


def extract(name, data):
    if sha256(data).hexdigest() != HASHES[name]:
        raise ValueError("Wrong input file or changed bytes. Use pinned raw file.")
    if name == "enron":
        counts = Counter(int(line) - 1 for line in data.splitlines())
        if counts.pop(0, 0) != 431:
            raise ValueError("Unexpected singleton count")
    else:
        groups = defaultdict(set)
        for line in data.splitlines():
            sender, recipient, second = map(int, line.split())
            if sender != recipient:
                groups[sender, second].add(recipient)
        counts = Counter(map(len, groups.values()))
    rows = ["recipients,events"] + [f"{k},{counts[k]}" for k in sorted(counts)]
    return ("\n".join(rows) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=HASHES)
    parser.add_argument("source", help="input path or - for standard input")
    parser.add_argument("--check", type=Path, help="compare output to this CSV")
    args = parser.parse_args()
    data = (sys.stdin.buffer.read() if args.source == "-"
            else Path(args.source).read_bytes())
    output = extract(args.name, data)
    if args.check is None:
        sys.stdout.buffer.write(output)
    elif args.check.read_bytes() != output:
        raise SystemExit("Histogram mismatch")
    else:
        print(args.name, "histogram matches")


if __name__ == "__main__":
    main()
