package scan

import (
	"math"
	"testing"

	"dna-motif-scanner/internal/fasta"
	"dna-motif-scanner/internal/pwm"
)

// tataMotif is the example TATA-box PWM used across the test suite.
func tataMotif(t *testing.T) *pwm.PWM {
	t.Helper()
	m, err := pwm.Build("TATA", [][]float64{
		{1, 0, 0, 19}, {19, 0, 0, 1}, {1, 0, 0, 19},
		{10, 0, 0, 10}, {19, 0, 0, 1}, {17, 1, 1, 1},
	}, pwm.UniformBackground(), 0.5)
	if err != nil {
		t.Fatal(err)
	}
	return m
}

// planted builds the example sequences: prom1 carries TATAAA at 21-26 (+),
// an E-box CAGCTG at 41-46, and TTTATA at 57-62 (TATAAA on the - strand);
// prom2 carries TATAAT at 11-16, CATATG at 31-36, and the near-miss
// TATACA at 51-56.
func planted(t *testing.T) []fasta.Record {
	t.Helper()
	records, err := fasta.ParseString(
		">prom1\n" +
			"GCGCGCGCGCGCGCGCGCGC" + "TATAAA" + "GCGCGCGCGCGCGC" + "CAGCTG" + "GCGCGCGCGC" + "TTTATA" + "GCGCGCGC\n" +
			">prom2\n" +
			"GCGCGCGCGC" + "TATAAT" + "GCGCGCGCGCGCGC" + "CATATG" + "GCGCGCGCGCGCGC" + "TATACA" + "GCGCGCGC\n")
	if err != nil {
		t.Fatal(err)
	}
	if len(records[0].Sequence) != 70 || len(records[1].Sequence) != 64 {
		t.Fatalf("lengths %d/%d, want 70/64", len(records[0].Sequence), len(records[1].Sequence))
	}
	return records
}

func findHit(hits []Hit, seqID string, start int, strand string) *Hit {
	for i := range hits {
		if hits[i].SeqID == seqID && hits[i].Start == start && hits[i].Strand == strand {
			return &hits[i]
		}
	}
	return nil
}

func TestScanPWMPlantedSites(t *testing.T) {
	records := planted(t)
	hits, err := ScanPWM(records, tataMotif(t), Options{MinRelScore: 0.85, HasMinRel: true})
	if err != nil {
		t.Fatalf("ScanPWM: %v", err)
	}
	type want struct {
		seq           string
		start, end    int
		strand, match string
	}
	wants := []want{
		{"prom1", 21, 26, "+", "TATAAA"},
		{"prom1", 57, 62, "-", "TATAAA"},
		{"prom2", 11, 16, "+", "TATAAT"},
	}
	if len(hits) != len(wants) {
		t.Fatalf("got %d hits %+v, want %d", len(hits), hits, len(wants))
	}
	for _, w := range wants {
		h := findHit(hits, w.seq, w.start, w.strand)
		if h == nil {
			t.Errorf("missing hit %s:%d (%s)", w.seq, w.start, w.strand)
			continue
		}
		if h.End != w.end || h.Matched != w.match {
			t.Errorf("hit %s:%d = end %d matched %s, want %d/%s", w.seq, w.start, h.End, h.Matched, w.end, w.match)
		}
		if h.RelScore < 0.85 || h.PValue <= 0 || h.PValue > 0.01 {
			t.Errorf("hit %s:%d rel=%v p=%v", w.seq, w.start, h.RelScore, h.PValue)
		}
	}
	// The near-miss TATACA at prom2:51 must not appear at this threshold.
	if h := findHit(hits, "prom2", 51, "+"); h != nil {
		t.Errorf("near-miss TATACA reported: %+v", h)
	}
	// Plus- and minus-strand consensus hits score identically.
	plus := findHit(hits, "prom1", 21, "+")
	minus := findHit(hits, "prom1", 57, "-")
	if plus != nil && minus != nil && math.Abs(plus.Score-minus.Score) > 1e-9 {
		t.Errorf("strand scores differ: %v vs %v", plus.Score, minus.Score)
	}
}

func TestScanPWMThresholds(t *testing.T) {
	records := planted(t)
	m := tataMotif(t)

	// Absolute threshold at the consensus score keeps only TATAAA hits.
	abs, err := ScanPWM(records, m, Options{MinScore: m.MaxScore() - 1e-9, HasMinScore: true})
	if err != nil {
		t.Fatal(err)
	}
	if len(abs) != 2 {
		t.Errorf("absolute threshold: got %d hits %+v, want 2", len(abs), abs)
	}

	// A very strict p-value threshold excludes everything above it.
	none, err := ScanPWM(records, m, Options{MaxPValue: 1e-12, HasMaxP: true})
	if err != nil {
		t.Fatal(err)
	}
	if len(none) != 0 {
		t.Errorf("p-value threshold: got %d hits, want 0", len(none))
	}

	// Strand restriction.
	plusOnly, err := ScanPWM(records, m, Options{MinRelScore: 0.85, HasMinRel: true, Strands: "+"})
	if err != nil {
		t.Fatal(err)
	}
	for _, h := range plusOnly {
		if h.Strand != "+" {
			t.Errorf("plus-only scan returned %s hit", h.Strand)
		}
	}
	if len(plusOnly) != 2 {
		t.Errorf("plus-only: got %d hits, want 2", len(plusOnly))
	}
}

func TestScanPWMOptionErrors(t *testing.T) {
	records := planted(t)
	m := tataMotif(t)
	for _, opts := range []Options{
		{MinRelScore: 1.5, HasMinRel: true},
		{MinRelScore: -0.1, HasMinRel: true},
		{MaxPValue: 0, HasMaxP: true},
		{MaxPValue: 2, HasMaxP: true},
		{Strands: "sideways"},
	} {
		if _, err := ScanPWM(records, m, opts); err == nil {
			t.Errorf("options %+v: expected error", opts)
		}
	}
}

func TestScanPWMShortSequenceAndN(t *testing.T) {
	m := tataMotif(t)
	records, err := fasta.ParseString(">short\nACG\n>withN\nGCGCTATANAGCGC\n")
	if err != nil {
		t.Fatal(err)
	}
	hits, err := ScanPWM(records, m, Options{})
	if err != nil {
		t.Fatal(err)
	}
	for _, h := range hits {
		if h.SeqID == "short" {
			t.Error("short sequence produced a hit")
		}
	}
	// TATANA window (positions 5-10 of withN): N scores 0, so the score
	// equals the sum of the other five columns' log-odds.
	h := findHit(hits, "withN", 5, "+")
	if h == nil {
		t.Fatal("expected TATANA hit at withN:5")
	}
	want := m.LogOdds[0][3] + m.LogOdds[1][0] + m.LogOdds[2][3] + m.LogOdds[3][0] + m.LogOdds[5][0]
	if math.Abs(h.Score-want) > 1e-9 {
		t.Errorf("N-window score = %v, want %v", h.Score, want)
	}
}

func TestScanPWMNonOverlap(t *testing.T) {
	// A poly-A motif over poly-A sequence: every window hits and overlaps.
	m, err := pwm.FromProbabilities("polyA", [][]float64{
		{0.97, 0.01, 0.01, 0.01}, {0.97, 0.01, 0.01, 0.01}, {0.97, 0.01, 0.01, 0.01},
	}, pwm.UniformBackground())
	if err != nil {
		t.Fatal(err)
	}
	records, _ := fasta.ParseString(">s\nAAAAAAAAAAAA\n")
	all, err := ScanPWM(records, m, Options{MinRelScore: 0.9, HasMinRel: true, Strands: "+"})
	if err != nil {
		t.Fatal(err)
	}
	if len(all) != 10 {
		t.Fatalf("overlapping scan: got %d hits, want 10", len(all))
	}
	kept, err := ScanPWM(records, m, Options{MinRelScore: 0.9, HasMinRel: true, Strands: "+", NonOverlap: true})
	if err != nil {
		t.Fatal(err)
	}
	if len(kept) != 4 {
		t.Errorf("non-overlap scan: got %d hits %+v, want 4", len(kept), kept)
	}
	for i := 0; i < len(kept); i++ {
		for j := i + 1; j < len(kept); j++ {
			if kept[i].Start <= kept[j].End && kept[j].Start <= kept[i].End {
				t.Errorf("kept hits overlap: %+v vs %+v", kept[i], kept[j])
			}
		}
	}
}

func TestScanIUPACPlantedEBox(t *testing.T) {
	records := planted(t)
	hits, err := ScanIUPAC(records, "CANNTG", 0, "both")
	if err != nil {
		t.Fatalf("ScanIUPAC: %v", err)
	}
	// CANNTG is a revcomp palindrome, so each site appears on both strands.
	if len(hits) != 4 {
		t.Fatalf("got %d hits %+v, want 4 (2 sites x 2 strands)", len(hits), hits)
	}
	for _, w := range []struct {
		seq    string
		start  int
		strand string
	}{
		{"prom1", 41, "+"}, {"prom1", 41, "-"},
		{"prom2", 31, "+"}, {"prom2", 31, "-"},
	} {
		h := findHit(hits, w.seq, w.start, w.strand)
		if h == nil {
			t.Errorf("missing E-box hit %s:%d (%s)", w.seq, w.start, w.strand)
			continue
		}
		if h.Score != 6 || h.RelScore != 1 {
			t.Errorf("E-box hit score/rel = %v/%v, want 6/1", h.Score, h.RelScore)
		}
		if math.Abs(h.PValue-1.0/256) > 1e-12 {
			t.Errorf("E-box p-value = %v, want 1/256", h.PValue)
		}
	}
	plus := findHit(hits, "prom1", 41, "+")
	if plus != nil && plus.Matched != "CAGCTG" {
		t.Errorf("prom1 E-box matched = %s, want CAGCTG", plus.Matched)
	}
}

func TestScanIUPACMismatchAndErrors(t *testing.T) {
	records := planted(t)
	// TATAWA with 0 mismatches: prom1:21 TATAAA (+) and prom1:57 TTTATA
	// (-, matched in motif orientation as TATAAA). prom2:11 TATAAT differs
	// at the last position, so it needs the 1-mismatch allowance below.
	hits, err := ScanIUPAC(records, "TATAWA", 0, "both")
	if err != nil {
		t.Fatal(err)
	}
	if len(hits) != 2 {
		t.Fatalf("got %d hits %+v, want 2", len(hits), hits)
	}
	minus := findHit(hits, "prom1", 57, "-")
	if minus == nil || minus.Matched != "TATAAA" {
		t.Errorf("minus hit = %+v, want matched TATAAA", minus)
	}
	// With 1 mismatch, TATAAT (prom2:11) and the near-miss TATACA
	// (prom2:51) both join on the plus strand.
	hits1, err := ScanIUPAC(records, "TATAWA", 1, "+")
	if err != nil {
		t.Fatal(err)
	}
	if findHit(hits1, "prom2", 51, "+") == nil {
		t.Error("1-mismatch scan should find TATACA at prom2:51")
	}
	if findHit(hits1, "prom2", 11, "+") == nil {
		t.Error("1-mismatch scan should find TATAAT at prom2:11")
	}
	if _, err := ScanIUPAC(records, "CANX", 0, "both"); err == nil {
		t.Error("expected error for invalid pattern")
	}
	if _, err := ScanIUPAC(records, "CANNTG", -1, "both"); err == nil {
		t.Error("expected error for negative mismatches")
	}
}
