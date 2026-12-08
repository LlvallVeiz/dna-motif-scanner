# Research notes: DNA motif representations and scanning

These notes record the theory behind `dna-motif-scanner`, what was taken
from the literature, and where this implementation deliberately stops
short of production tools such as FIMO or MEME.

## 1. Why position weight matrices

A transcription-factor binding site is not a single string but a family of
similar strings. Stormo (2000) reviews the standard representation: align
known sites, count bases per column to get a **position frequency matrix
(PFM)**, normalise columns to probabilities (a **position probability
matrix, PPM**), and score a candidate sequence with the log-odds sum

```
score(s) = sum_i log2( p_i(s_i) / bg(s_i) )
```

where `bg` is a background base distribution. The log-odds form is not
arbitrary: it is the log-likelihood ratio between "this sequence was drawn
from the motif model" and "this sequence was drawn from the background",
assuming positions are independent. Positive scores favour the motif
model; the score of the consensus sequence is the maximum.

Two practical consequences are implemented here:

- **Pseudocounts.** A zero count would give `log2(0) = -inf`, ruling out a
  base forever on the basis of finite data. `pwm.Build` therefore requires
  a pseudocount `pc > 0` and uses `p = (count + pc) / (total + 4*pc)`.
- **The ambiguous base N scores 0.** Its likelihood ratio is
  `sum_b bg_b * (p_b / bg_b) = sum_b p_b = 1`, so `log2(1) = 0`. An unknown
  base is neutral evidence, neither for nor against the motif.

Real PFMs for hundreds of transcription factors are curated by the JASPAR
database (Fornes et al., 2020); this tool accepts such matrices in its JSON
or MEME-subset formats rather than bundling any.

## 2. Information content and sequence logos

Schneider & Stephens (1990) introduced sequence logos, where each column's
height is its **information content** in bits:

```
IC_i = sum_b p_ib * log2( p_ib / bg_b )
```

This is the relative entropy of the column against the background. With a
uniform background a perfectly conserved column has 2 bits, a uniform
column 0 bits, and a 50/50 two-base column 1 bit. The total IC of a motif
is a quick specificity summary: under an iid background, a motif with
total IC of `I` bits is expected to occur by chance roughly once every
`2^I` positions at consensus strength. The example TATA motif in this
repository has a total IC of 7.0118 bits (measured, see
`examples/output/info_tata.txt`).

## 3. IUPAC patterns: the discrete ancestor

Before PWMs, binding sites were written as consensus strings with IUPAC
ambiguity codes (Cornish-Bowden, 1985): `R` = A/G, `W` = A/T, `N` = any
base, and so on. A pattern such as the E-box `CANNTG` is a special case of
a PWM with hard 0/1 columns. IUPAC matching here allows a mismatch budget
and reports an exact p-value: for a uniform iid background each position
matches with probability `|set|/4`, and a small dynamic program gives
`P(mismatches <= k)` exactly. For `CANNTG` with zero mismatches that is
`(1/4)^4 = 1/256 = 0.003906`, which is what the scanner reports.

One subtlety: an `N` in the *sequence* matches only the pattern code `N`.
An unknown base cannot confirm a specific code. This differs from PWM
scoring, where sequence `N` is neutral (score 0), because a pattern match
is a claim about specific bases.

## 4. P-values by dynamic programming

A raw log-odds score is not comparable across motifs. FIMO (Grant, Bailey
& Noble, 2011) converts scores to p-values under an iid background model:
`p(s) = P(score >= s)`. Enumerating all `4^w` sequences is impossible for
wide motifs, so the score distribution is built by dynamic programming:
discretise each column's four log-odds values (scale 1000 here, so the
rounding error per column is at most 0.0005 bits), then convolve the
column distributions one at a time. `internal/stats` implements exactly
this, and its tests verify the DP against brute-force enumeration for a
width-3 motif whose log-odds are integers (where discretisation is exact)
and, with a small tolerance, for the width-6 TATA motif.

The iid background is a modelling choice, not a truth: real genomes have
local composition structure (CpG islands, repeats) that an iid model
ignores, so p-values are best read as a ranking device. FIMO additionally
reports q-values (false-discovery-rate estimates); this tool does not.

## 5. Motif discovery: what the k-mer heuristic is and is not

Given unaligned sequences, the classic approach is expectation
maximisation: MEME (Bailey & Elkan, 1994) alternates between estimating a
PWM and soft-assigning sites to it, and Hertz & Stormo (1999) describe
statistically principled pattern identification in the same spirit.
Earlier tools counted words directly (Staden, 1989).

`internal/discovery` is intentionally in the word-counting family: count
canonical k-mers (a k-mer merged with its reverse complement) in a
foreground and a background set, then rank by fold enrichment and a
Poisson z-score `(observed - expected) / sqrt(expected)` with add-0.5
smoothed background frequencies. It is labelled exploratory everywhere it
appears because:

- neighbouring k-mers overlap, so counts are not independent;
- boundary k-mers spanning a real site and its flanks get counted too
  (in the bundled example the top-ranked k-mer is the boundary word
  `AGCGCG`, ahead of the planted `TATAAA`);
- there is no multiple-testing correction across the `4^k` candidates.

It is a shortlist generator for follow-up with a PWM method, nothing more.

## 6. Design choices in this implementation

- **Both strands, always explicit.** The minus strand is scored with the
  reverse-complement PWM; hits report forward-strand 1-based coordinates
  and the matched sequence in motif orientation.
- **Three threshold types** (absolute score, relative score in [0, 1],
  p-value) because each answers a different question: absolute scores are
  comparable across sequences for one motif, relative scores are intuitive
  ("within 15% of consensus"), p-values are comparable across motifs.
- **Backgrounds**: uniform, or estimated from the scanned sequences with
  add-one smoothing. The background is part of the motif object, so scores,
  IC, and p-values always use the same one.
- **MEME subset**: only `MOTIF` names and `letter-probability matrix`
  blocks with `alength= 4` are read; everything else in a MEME file is
  ignored, and the background comes from `--bg`, not the file. This covers
  matrices exported by MEME and JASPAR-style downloads without pretending
  to be a full MEME parser.

## References

- Bailey, T. L., & Elkan, C. (1994). Fitting a mixture model by expectation
  maximization to discover motifs in biopolymers. *Proceedings of the
  Second International Conference on Intelligent Systems for Molecular
  Biology (ISMB)*.
- Cornish-Bowden, A. (1985). Nomenclature for incompletely specified bases
  in nucleic acid sequences: recommendations 1984. *Nucleic Acids
  Research*, 13(9), 3021–3030.
- Fornes, O., et al. (2020). JASPAR 2020: update of the open-access
  database of transcription factor binding profiles. *Nucleic Acids
  Research*, 48(D1), D87–D92.
- Grant, C. E., Bailey, T. L., & Noble, W. S. (2011). FIMO: scanning for
  occurrences of a given motif. *Bioinformatics*, 27(7), 1017–1018.
  https://doi.org/10.1093/bioinformatics/btr064
- Hertz, G. Z., & Stormo, G. D. (1999). Identifying DNA and protein
  patterns with statistically significant alignments of multiple sequences.
  *Bioinformatics*, 15(7–8), 563–577.
- Schneider, T. D., & Stephens, R. M. (1990). Sequence logos: a new way to
  display consensus sequences. *Nucleic Acids Research*, 18(20),
  6097–6100.
- Staden, R. (1989). Methods for discovering novel motifs in nucleic acid
  sequences. *Computer Applications in the Biosciences*, 5(4), 293–298.
- Stormo, G. D. (2000). DNA binding sites: representation and discovery.
  *Bioinformatics*, 16(1), 16–23.
