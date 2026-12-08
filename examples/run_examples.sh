#!/usr/bin/env bash
# Regenerates every file in examples/output/ from the real binary.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="$(mktemp -d)/motifscan"
OUT="$ROOT/examples/output"
DATA="$ROOT/examples/data"
mkdir -p "$OUT"

(cd "$ROOT" && go build -o "$BIN" ./cmd/motifscan)

# 1. PWM scan of the planted promoters (JSON PFM motif).
"$BIN" scan --motif "$DATA/tata_pfm.json" --fasta "$DATA/promoters.fa" \
  --min-rel 0.85 > "$OUT/scan_tata.tsv"

# 2. Same scan from the MEME-format motif (must agree with step 1).
"$BIN" scan --motif "$DATA/tata_meme.txt" --fasta "$DATA/promoters.fa" \
  --min-rel 0.85 > "$OUT/scan_tata_meme.tsv"

# 3. IUPAC scan for the E-box pattern CANNTG.
"$BIN" iupac --pattern CANNTG --fasta "$DATA/promoters.fa" \
  > "$OUT/iupac_ebox.tsv"

# 4. Build the PWM from the PFM and show the matrices.
"$BIN" build --pfm "$DATA/tata_pfm.json" > "$OUT/build_tata.txt"

# 5. Motif summary (consensus, information content, score range).
"$BIN" info --motif "$DATA/tata_pfm.json" > "$OUT/info_tata.txt"

# 6. Exploratory k-mer enrichment: promoters vs GC-repeat background.
"$BIN" discover --fg "$DATA/promoters.fa" --bg "$DATA/background.fa" \
  --k 6 --min-count 2 --top 20 > "$OUT/discover_kmers.tsv"

# 7. Independent Python cross-check of the log-odds and p-value maths.
python3 "$ROOT/scripts/reference_check.py" > "$OUT/reference_check.txt"

echo "example outputs written to $OUT"
