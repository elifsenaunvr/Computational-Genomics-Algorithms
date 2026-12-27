"""Run both algorithms for several k values, several times each, and report
best / average score, consensus and execution time.

Usage:
    python run_experiments.py input.txt
    python run_experiments.py input.txt --runs 5 --ks 8 9 10
"""
import argparse
import statistics
import time

from motif_common import read_sequences, consensus
from randomized_motif_search import randomized_motif_search
from gibbs_sampler import gibbs_sampler


def main():
    # Parse CLI arguments for input file, k values, run count, and restarts
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("--runs", type=int, default=5, help="independent runs per (algorithm, k)")
    ap.add_argument("--ks", type=int, nargs="+", default=[8, 9, 10])
    ap.add_argument("--rms-restarts", type=int, default=1000)
    ap.add_argument("--gibbs-restarts", type=int, default=50)
    args = ap.parse_args()

    # Load DNA sequences and initialize output lines
    seqs = read_sequences(args.input)
    lines = []

    # Print and store each summary line so it can be written to results.txt
    def log(s=""):
        print(s)
        lines.append(s)

    log(f"{len(seqs)} sequences of length {len(seqs[0])}; {args.runs} runs per setting")
    log(f"RMS restarts per run: {args.rms_restarts}   Gibbs restarts per run: {args.gibbs_restarts}")
    header = f"{'Algorithm':<8} {'k':>2} {'Best':>5} {'Average':>8} {'All scores':<22} {'Avg time (s)':>12}  Best consensus"
    log(header)
    log("-" * len(header))

    # Evaluate each motif length k across both algorithms
    for k in args.ks:
        for name in ("RMS", "Gibbs"):
            scores, times = [], []
            best = None  # (score, motifs) across all runs for this (algorithm, k)

            for run in range(args.runs):
                # Deterministic seed per (k, run) for reproducibility
                seed = 1000 * k + run
                t0 = time.perf_counter()

                if name == "RMS":
                    _, motifs, sc = randomized_motif_search(seqs, k, args.rms_restarts, seed)
                else:
                    _, motifs, sc, _ = gibbs_sampler(seqs, k, args.gibbs_restarts, seed)

                times.append(time.perf_counter() - t0)
                scores.append(sc)

                # Track the best motif set (lowest mismatch score)
                if best is None or sc < best[0]:
                    best = (sc, motifs)

            # Save best motifs for WebLogo visualization
            fn = f"motifs_{name}_k{k}.txt"
            with open(fn, "w") as f:
                f.write("\n".join(best[1]) + "\n")

            log(f"{name:<8} {k:>2} {min(scores):>5} {statistics.mean(scores):>8.1f} "
                f"{str(scores):<22} {statistics.mean(times):>12.2f}  {consensus(best[1])}")

    log("\nBest motifs for each (algorithm, k) saved as motifs_<algo>_k<k>.txt ")

    # Write full experiment summary to disk
    with open("results.txt", "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()