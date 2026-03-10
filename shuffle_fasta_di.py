#!/usr/bin/env python3
import sys
import random
from collections import defaultdict

def read_fasta(path):
    name = None
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:]
                seq = []
            else:
                seq.append(line)
        if name is not None:
            yield name, "".join(seq)

def write_fasta(records, path, width=60):
    with open(path, "w") as out:
        for name, seq in records:
            out.write(f">{name}\n")
            for i in range(0, len(seq), width):
                out.write(seq[i:i+width] + "\n")

def dinuc_shuffle(seq, rng):
    if len(seq) < 2:
        return seq

    edges = defaultdict(list)
    for i in range(len(seq) - 1):
        edges[seq[i]].append(seq[i + 1])

    for k in edges:
        rng.shuffle(edges[k])

    start = seq[0]
    result = [start]
    current = start

    for _ in range(len(seq) - 1):
        if not edges[current]:
            remaining = [b for vals in edges.values() for b in vals]
            if not remaining:
                break
            current = rng.choice(list(edges.keys()))
            if not edges[current]:
                current = rng.choice(remaining)
        nxt = edges[current].pop()
        result.append(nxt)
        current = nxt

    return "".join(result)

def main():
    if len(sys.argv) != 4:
        sys.exit(f"Usage: {sys.argv[0]} in.fa out.fa seed")

    in_fa, out_fa, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rng = random.Random(seed)

    shuffled = []
    for name, seq in read_fasta(in_fa):
        shuffled.append((name, dinuc_shuffle(seq, rng)))

    write_fasta(shuffled, out_fa)

if __name__ == "__main__":
    main()