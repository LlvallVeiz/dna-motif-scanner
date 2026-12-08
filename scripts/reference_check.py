#!/usr/bin/env python3
"""Independent cross-check of dna-motif-scanner's maths.

Recomputes, in plain Python (no shared code with the Go implementation):

1. the TATA PWM log-odds scores for the planted sites, from the PFM in
   examples/data/tata_pfm.json with pseudocount 0.5 and uniform background;
2. the brute-force p-value P(score >= s) for the width-3 integer motif
   used in internal/stats tests, by enumerating all 64 sequences;
3. the planted coordinates in examples/data/promoters.fa by string search.

Run: python3 scripts/reference_check.py
"""

import itertools
import json
import math
import os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
BASES = "ACGT"
BG = {b: 0.25 for b in BASES}
PC = 0.5


def build_pwm(counts):
    pwm = []
    for col in counts:
        total = sum(col) + 4 * PC
        pwm.append({b: (col[i] + PC) / total for i, b in enumerate(BASES)})
    return pwm


def score(pwm, seq):
    return sum(math.log2(pwm[i][base] / BG[base]) for i, base in enumerate(seq))


def information_content(pwm):
    total = 0.0
    for col in pwm:
        for b in BASES:
            p = col[b]
            if p > 0:
                total += p * math.log2(p / BG[b])
    return total


def brute_force_pvalue(logodds, threshold):
    """P(score >= threshold) over all 4^w sequences, uniform background."""
    w = len(logodds)
    p = 0.0
    for seq in itertools.product(BASES, repeat=w):
        s = sum(logodds[i][BASES.index(b)] for i, b in enumerate(seq))
        if s >= threshold - 1e-12:
            p += 0.25 ** w
    return p


def main():
    with open(os.path.join(ROOT, "examples/data/tata_pfm.json")) as fh:
        motif = json.load(fh)
    pwm = build_pwm(motif["counts"])

    print("== TATA PWM (pseudocount 0.5, uniform background) ==")
    for seq in ["TATAAA", "TATAAT", "TATACA"]:
        print(f"score({seq}) = {score(pwm, seq):.4f}")
    max_score = sum(max(math.log2(col[b] / BG[b]) for b in BASES) for col in pwm)
    min_score = sum(min(math.log2(col[b] / BG[b]) for b in BASES) for col in pwm)
    print(f"max score = {max_score:.4f}")
    print(f"min score = {min_score:.4f}")
    for seq in ["TATAAA", "TATAAT", "TATACA"]:
        rel = (score(pwm, seq) - min_score) / (max_score - min_score)
        print(f"rel_score({seq}) = {rel:.4f}")
    print(f"total information content = {information_content(pwm):.4f} bits")

    print()
    print("== brute-force p-values, width-3 integer motif ==")
    probs = [
        [0.5, 0.25, 0.125, 0.125],
        [0.25, 0.5, 0.125, 0.125],
        [0.125, 0.125, 0.5, 0.25],
    ]
    logodds = [[math.log2(p / 0.25) for p in col] for col in probs]
    for s in [3, 2, 0, -3]:
        print(f"P(score >= {s}) = {brute_force_pvalue(logodds, s):.6f}")

    print()
    print("== planted sites in promoters.fa (1-based) ==")
    seqs = {}
    name = None
    with open(os.path.join(ROOT, "examples/data/promoters.fa")) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = ""
            elif line:
                seqs[name] += line
    for name, seq in seqs.items():
        for site in ["TATAAA", "TATAAT", "TATACA", "CAGCTG", "CATATG", "TTTATA"]:
            start = seq.find(site)
            while start != -1:
                print(f"{name}: {site} at {start + 1}-{start + len(site)}")
                start = seq.find(site, start + 1)


if __name__ == "__main__":
    main()
