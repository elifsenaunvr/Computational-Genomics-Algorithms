# Motif Finding: Randomized Motif Search vs. Gibbs Sampler

Pure-Python implementations of two classic motif-finding algorithms, **Randomized Motif Search (RMS)** and the **Gibbs Sampler**, plus a script that benchmarks them on synthetic DNA data with a planted, mutated motif.

Given a set of DNA strings, each algorithm looks for one k-mer per string such that the k-mers are as similar to each other as possible, then reports the **consensus string** of the motifs it found. No external packages are needed (standard library only).

## Contents

| File | Purpose |
|---|---|
| `randomized_motif_search.py` | Randomized Motif Search. CLI: input file and `k`. |
| `gibbs_sampler.py` | Gibbs Sampler. CLI: input file and `k`. |
| `run_experiments.py` | Runs both algorithms for k = 8, 9, 10, several runs each, and reports best/average score, consensus and execution time. |
| `motif_common.py` | Shared code: file reading, score, consensus, profile matrix. |
| `input.txt` | Example input: 10 random DNA strings of length 500, each with a planted mutated 9-mer. |
| `motifs_RMS_k8.txt`, `motifs_RMS_k9.txt`, `motifs_RMS_k10.txt` | Best motifs found by Randomized Motif Search for each k (one per line, WebLogo-ready). |
| `motifs_Gibbs_k8.txt`, `motifs_Gibbs_k9.txt`, `motifs_Gibbs_k10.txt` | Best motifs found by the Gibbs Sampler for each k. |
| `results.txt` | Output of one experiment run (see Results). |

## Requirements

Python 3.8 or newer. Nothing to install.

## Usage

Run a single algorithm for one value of k:

```bash
python randomized_motif_search.py input.txt 9
python gibbs_sampler.py input.txt 9
```

Run the full comparison (k = 8, 9, 10, 5 runs per setting):

```bash
python run_experiments.py input.txt
```

### Options

| Option | Applies to | Default | Meaning |
|---|---|---|---|
| `--restarts N` | RMS, Gibbs | 1000 (RMS), 50 (Gibbs) | Number of random starts; the best result is kept |
| `--check-every N` | Gibbs | 10 | Check the score every N iterations for the stopping rule |
| `--seed S` | RMS, Gibbs | random | Seed for reproducible runs |
| `--out FILE` | RMS, Gibbs | none | Write the motifs, one per line, to `FILE` |
| `--runs N` | `run_experiments.py` | 5 | Independent runs per algorithm and k |
| `--ks K [K ...]` | `run_experiments.py` | 8 9 10 | Values of k to test |
| `--rms-restarts`, `--gibbs-restarts` | `run_experiments.py` | 1000, 50 | Restarts per run for each algorithm |

`run_experiments.py` saves the best motifs for each algorithm and k as `motifs_<algo>_k<k>.txt` and writes the summary table to a text file (`results_summary.txt` by default; renamed `results.txt` in this repository).

### Drawing the consensus logo

The motif files have one motif per line. Paste their contents as sequence data into [WebLogo](http://weblogo.threeplusone.com/create.cgi) to draw the consensus sequence logo.

## Input format

A plain text file with one DNA string (A/C/G/T) per line. The included `input.txt` was generated as follows:

- 10 random DNA strings, 500 bases each.
- One random 9-mer (`AGACTTTCA`) is chosen as the "true" motif.
- For each string, a copy of that 9-mer gets **4 mutations** at random distinct positions (each replaced by a different base) and is inserted at a random position between 0 and 491.

Any file in the same format (one DNA string per line) can be used instead.

## How it works

**Score.** For each column of the motif matrix, count the letters that differ from the most common letter, and sum over all columns. Lower is better; 0 means all motifs are identical.

**Profile.** Built from the current motifs with a pseudocount of 1 (Laplace smoothing), so no k-mer has probability zero.

**Randomized Motif Search.** Start from random k-mers, then repeat: build a profile from the current motifs and replace each motif with the most probable k-mer in its string under that profile. Stop when the score no longer improves. Repeat from many random starts and keep the best result.

**Gibbs Sampler.** Start from random k-mers, then repeat: pick one string at random, remove its motif, build a profile from the other motifs, and sample a new k-mer for that string with probability proportional to its profile probability. The best score is checked every 10 iterations, and the run stops when it did not improve over the last 10 iterations. Because one start can stop quickly, the sampler is run from multiple random starts and the best result is kept.

## Results

One run of `run_experiments.py input.txt` (5 runs per setting; scores are mismatches, lower is better):

| Algorithm | k | Best | Average | Avg time (s) | Best consensus |
|---|---|---|---|---|---|
| RMS | 8 | 13 | 13.0 | 6.87 | TTAGCAAC |
| Gibbs | 8 | 19 | 22.0 | 0.39 | AGCGGAGC |
| RMS | 9 | 15 | 16.6 | 7.83 | ACAGTATTG |
| Gibbs | 9 | 23 | 25.8 | 0.60 | GCCCCTTTG |
| RMS | 10 | 21 | 22.0 | 8.05 | ACAGTATTGG |
| Gibbs | 10 | 26 | 29.6 | 0.51 | TGCGCCGGTA |

Timings depend on your machine, and scores vary with the random seed.

**Observations**

- RMS (1000 restarts) found lower scores than the Gibbs Sampler (50 restarts) at every k, but took roughly 15 times longer. Gibbs is much faster but less consistent between runs.
- Scores rise with k, since each extra column can add mismatches.
- **The planted motif was not recovered.** The planted 9-mers score 40 against their own consensus (`AGACTCTCA`), while the algorithms found lower-scoring motifs elsewhere in the random background. With 4 mutations in 9 bases and 10 strings of length 500, chance similarity among the ~4,900 candidate positions is stronger than the planted signal. A lower score therefore does not mean a better biological answer here. Using fewer mutations, more or shorter strings, or a longer motif would make recovery realistic.

## License

Add a license of your choice (for example MIT) before publishing.
