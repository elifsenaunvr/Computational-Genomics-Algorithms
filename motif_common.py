"""Shared helpers for Randomized Motif Search and Gibbs Sampler.

Score convention: for every column of the motif matrix, count the letters that
differ from the most common letter (the consensus letter), then sum over the
columns. 
"""

BASES = "ACGT"


def read_sequences(path):
    """Read one DNA string per non-empty line."""
    seqs = []
    with open(path) as f:
        for line in f:
            s = line.strip().upper()
            if s:
                seqs.append(s)
    if not seqs:
        raise ValueError(f"No sequences found in {path}")
    return seqs


def motifs_from_positions(seqs, positions, k):
    return [s[p:p + k] for s, p in zip(seqs, positions)]


def score(motifs):
    """Sum over columns of (number of motifs - count of the most common base)."""
    k = len(motifs[0])
    t = len(motifs)
    total = 0
    for j in range(k):
        col = [m[j] for m in motifs]
        total += t - max(col.count(b) for b in BASES)
    return total


def consensus(motifs):
    """Most common base in each column (ties broken in A, C, G, T order)."""
    k = len(motifs[0])
    out = []
    for j in range(k):
        col = [m[j] for m in motifs]
        out.append(max(BASES, key=lambda b: col.count(b)))
    return "".join(out)


def build_profile(motifs, pseudocount=1):
    """Profile matrix with Laplace pseudocounts: profile[j][base] = probability."""
    k = len(motifs[0])
    t = len(motifs)
    denom = t + pseudocount * len(BASES)
    profile = []
    for j in range(k):
        col = [m[j] for m in motifs]
        profile.append({b: (col.count(b) + pseudocount) / denom for b in BASES})
    return profile


def kmer_probability(kmer, profile):
    p = 1.0
    for j, ch in enumerate(kmer):
        p *= profile[j][ch]
    return p


def kmer_probabilities(seq, k, profile):
    """Probability of every k-mer of seq under the profile (index = start position)."""
    return [kmer_probability(seq[i:i + k], profile) for i in range(len(seq) - k + 1)]


def profile_most_probable_position(seq, k, profile):
    """Start of the k-mer in seq that is most probable under the profile
    (first one wins on ties)."""
    probs = kmer_probabilities(seq, k, profile)
    return max(range(len(probs)), key=probs.__getitem__)
