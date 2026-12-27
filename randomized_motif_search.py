"""Randomized Motif Search.

Usage:
    python randomized_motif_search.py input.txt 9
    python randomized_motif_search.py input.txt 9 --restarts 1000 --seed 1
"""
import argparse
import random
import time

from motif_common import (
    read_sequences, motifs_from_positions, score, consensus,
    build_profile, profile_most_probable_position,
)


def randomized_motif_search_once(seqs, k, rng):
    """One start: random motifs, then repeat profile -> best k-mers until the
    score stops improving."""
    # Pick random starting positions and extract initial k-mer motifs
    positions = [rng.randint(0, len(s) - k) for s in seqs]
    motifs = motifs_from_positions(seqs, positions, k)
    best_pos, best_score = positions, score(motifs)

    while True:
        # Build profile with pseudocounts and find most probable k-mer per sequence
        profile = build_profile(motifs)
        positions = [profile_most_probable_position(s, k, profile) for s in seqs]
        motifs = motifs_from_positions(seqs, positions, k)
        sc = score(motifs)

        # Continue while mismatch score improves; stop when no improvement occurs
        if sc < best_score:
            best_pos, best_score = positions, sc
        else:
            return best_pos, best_score


def randomized_motif_search(seqs, k, restarts=1000, seed=None):
    """Repeat the one-start search `restarts` times and keep the best result.
    Returns (positions, motifs, score)."""
    if restarts < 1:
        raise ValueError("restarts must be at least 1")

    # Initialize RNG once per search and track the best run across restarts
    rng = random.Random(seed)
    best_pos, best_score = None, None

    for _ in range(restarts):
        pos, sc = randomized_motif_search_once(seqs, k, rng)
        if best_score is None or sc < best_score:
            best_pos, best_score = pos, sc

    return best_pos, motifs_from_positions(seqs, best_pos, k), best_score


def main():
    # Parse CLI arguments for input sequences, motif length k, and search options
    ap = argparse.ArgumentParser(description="Randomized Motif Search")
    ap.add_argument("input", help="file with one DNA string per line")
    ap.add_argument("k", type=int, help="motif length")
    ap.add_argument("--restarts", type=int, default=1000,
                    help="number of random starts (default 1000)")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--out", default=None,
                    help="write the motifs here (one per line, WebLogo-ready)")
    args = ap.parse_args()

    # Run RMS and measure total wall-clock execution time
    seqs = read_sequences(args.input)
    t0 = time.perf_counter()
    positions, motifs, sc = randomized_motif_search(seqs, args.k, args.restarts, args.seed)
    elapsed = time.perf_counter() - t0

    # Print motif positions, score, consensus, and runtime summary
    print(f"Randomized Motif Search  k={args.k}  restarts={args.restarts}")
    for i, (m, p) in enumerate(zip(motifs, positions), 1):
        print(f"  seq {i:2d}  pos {p:3d}  {m}")
    print(f"Score (lower is better): {sc}")
    print(f"Consensus: {consensus(motifs)}")
    print(f"Time: {elapsed:.2f} s")

    # Optionally save winning motifs for WebLogo
    if args.out:
        with open(args.out, "w") as f:
            f.write("\n".join(motifs) + "\n")
        print(f"Motifs written to {args.out}")


if __name__ == "__main__":
    main()