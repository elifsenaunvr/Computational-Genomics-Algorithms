"""Gibbs Sampler for motif finding.

Stopping rule: every `--check-every` iterations (default 10), check the
current score. If it remained the same as at the previous check, stop.

Usage:
    python gibbs_sampler.py input.txt 9
    python gibbs_sampler.py input.txt 9 --restarts 50 --seed 1
"""
import argparse
import random
import time

from motif_common import (
    read_sequences, motifs_from_positions, score, consensus,
    build_profile, kmer_probabilities,
)


def weighted_choice_index(weights, rng):
    """Pick an index weighted by `weights`; fall back to uniform if sum is 0."""
    total = sum(weights)
    if total <= 0.0:
        return rng.randrange(len(weights))
    return rng.choices(range(len(weights)), weights=weights, k=1)[0]


def gibbs_sampler_once(seqs, k, rng, check_every=10, max_iter=100000):
    """One start. Returns (best_positions, best_score, iterations)."""
    # Initialize random starting positions and initial motif set
    t = len(seqs)
    positions = [rng.randint(0, len(s) - k) for s in seqs]
    motifs = motifs_from_positions(seqs, positions, k)

    # Track the best alignment seen during this run and the last checkpoint score
    current_score = score(motifs)
    best_pos, best_score = positions[:], current_score
    score_at_last_check = current_score

    iteration = 0
    while iteration < max_iter:
        iteration += 1

        # 1. Randomly hold out one sequence from the current motif set
        i = rng.randrange(t)
        others = motifs[:i] + motifs[i + 1:]

        # 2. Build a profile matrix from the remaining t-1 motifs (with pseudocounts)
        profile = build_profile(others)

        # 3. Sample a new k-mer position in sequence i proportional to profile probabilities
        weights = kmer_probabilities(seqs[i], k, profile)
        new_pos = weighted_choice_index(weights, rng)
        positions[i] = new_pos
        motifs[i] = seqs[i][new_pos:new_pos + k]

        # Update best positions if the new motif set improves the mismatch score
        current_score = score(motifs)
        if current_score < best_score:
            best_pos, best_score = positions[:], current_score

        # 4. Check progress every `check_every` iterations; stop if score hasn't changed
        if iteration % check_every == 0:
            if current_score == score_at_last_check:
                break
            score_at_last_check = current_score

    return best_pos, best_score, iteration


def gibbs_sampler(seqs, k, restarts=50, seed=None, check_every=10):
    """Repeat the sampler `restarts` times, keep the best.
    Returns (positions, motifs, score, total_iterations)."""
    if restarts < 1:
        raise ValueError("restarts must be at least 1")

    # Run multiple independent restarts and keep the lowest-scoring alignment
    rng = random.Random(seed)
    best_pos, best_score, total_iters = None, None, 0

    for _ in range(restarts):
        pos, sc, iters = gibbs_sampler_once(seqs, k, rng, check_every)
        total_iters += iters
        if best_score is None or sc < best_score:
            best_pos, best_score = pos, sc

    return best_pos, motifs_from_positions(seqs, best_pos, k), best_score, total_iters


def main():
    # Parse CLI arguments for input file, motif length k, and sampler settings
    ap = argparse.ArgumentParser(description="Gibbs Sampler motif finder")
    ap.add_argument("input", help="file with one DNA string per line")
    ap.add_argument("k", type=int, help="motif length")
    ap.add_argument("--restarts", type=int, default=50,
                    help="number of random starts (default 50)")
    ap.add_argument("--check-every", type=int, default=10,
                    help="check the score every N iterations (default 10)")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--out", default=None,
                    help="write the motifs here (one per line, WebLogo-ready)")
    args = ap.parse_args()

    # Run Gibbs Sampler and measure wall-clock execution time
    seqs = read_sequences(args.input)
    t0 = time.perf_counter()
    positions, motifs, sc, iters = gibbs_sampler(
        seqs, args.k, args.restarts, args.seed, args.check_every)
    elapsed = time.perf_counter() - t0

    # Print selected motifs, score, consensus, iteration count, and runtime
    print(f"Gibbs Sampler  k={args.k}  restarts={args.restarts}")
    for i, (m, p) in enumerate(zip(motifs, positions), 1):
        print(f"  seq {i:2d}  pos {p:3d}  {m}")
    print(f"Score (lower is better): {sc}")
    print(f"Consensus: {consensus(motifs)}")
    print(f"Total iterations: {iters}   Time: {elapsed:.2f} s")

    # Optionally save best motifs to a file for WebLogo
    if args.out:
        with open(args.out, "w") as f:
            f.write("\n".join(motifs) + "\n")
        print(f"Motifs written to {args.out}")


if __name__ == "__main__":
    main()