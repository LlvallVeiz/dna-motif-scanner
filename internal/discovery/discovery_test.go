package discovery

import (
	"math"
	"testing"
)

func TestCountKmersCanonical(t *testing.T) {
	// TATAAA and its revcomp TTTATA merge under TATAAA.
	counts, total, err := CountKmers([]string{"TATAAA", "TTTATA"}, 6)
	if err != nil {
		t.Fatal(err)
	}
	if total != 2 || counts["TATAAA"] != 2 {
		t.Errorf("counts = %v total %d, want TATAAA:2 total 2", counts, total)
	}
	// Overlapping windows: AAAA with k=2 gives AA x3.
	counts, total, _ = CountKmers([]string{"AAAA"}, 2)
	if total != 3 || counts["AA"] != 3 {
		t.Errorf("counts = %v total %d, want AA:3 total 3", counts, total)
	}
	// Windows containing N are skipped: AANAA, k=2 -> AA, AN(skip), NA(skip), AA.
	counts, total, _ = CountKmers([]string{"AANAA"}, 2)
	if total != 2 || counts["AA"] != 2 {
		t.Errorf("counts = %v total %d, want AA:2 total 2", counts, total)
	}
	if _, _, err := CountKmers([]string{"ACGT"}, 0); err == nil {
		t.Error("expected error for k=0")
	}
}

func TestCanonical(t *testing.T) {
	tests := []struct{ in, want string }{
		{"TATAAA", "TATAAA"},
		{"TTTATA", "TATAAA"},
		{"ACGT", "ACGT"}, // revcomp palindrome
		{"TTTT", "AAAA"},
		{"CGCG", "CGCG"},
	}
	for _, tt := range tests {
		got, err := Canonical(tt.in)
		if err != nil {
			t.Fatal(err)
		}
		if got != tt.want {
			t.Errorf("Canonical(%s) = %s, want %s", tt.in, got, tt.want)
		}
	}
}

func TestEnrichmentHandCalculation(t *testing.T) {
	// Foreground: AAAAAA -> k=2 windows: AA x5 (total 5).
	// Background: CCCCCC -> CC x5 (total 5). Distinct canonical k-mers:
	// AA and CC (CC revcomp GG, canonical CC) -> K=2.
	// bgFreq(AA) = (0+0.5)/(5+1) = 1/12; expected = 5/12; fold = 1/(1/12)=12;
	// z = (5 - 5/12)/sqrt(5/12).
	results, err := Enrichment([]string{"AAAAAA"}, []string{"CCCCCC"}, 2, 1)
	if err != nil {
		t.Fatalf("Enrichment: %v", err)
	}
	if len(results) != 1 {
		t.Fatalf("got %d results %+v, want 1", len(results), results)
	}
	r := results[0]
	if r.Kmer != "AA" || r.FGCount != 5 || r.BGCount != 0 {
		t.Errorf("result = %+v", r)
	}
	if math.Abs(r.Expected-5.0/12) > 1e-12 {
		t.Errorf("Expected = %v, want %v", r.Expected, 5.0/12)
	}
	if math.Abs(r.Fold-12) > 1e-9 {
		t.Errorf("Fold = %v, want 12", r.Fold)
	}
	wantZ := (5 - 5.0/12) / math.Sqrt(5.0/12)
	if math.Abs(r.Z-wantZ) > 1e-9 {
		t.Errorf("Z = %v, want %v", r.Z, wantZ)
	}
}

func TestEnrichmentPlantedMotifRanksFirst(t *testing.T) {
	// N-runs separate the planted sites so no boundary k-mers are counted:
	// each foreground sequence contributes exactly three TATAAA windows.
	fg := []string{
		"TATAAANNNNNNTATAAANNNNNNTATAAA",
		"TATAAANNNNNNTATAAANNNNNNTATAAA",
	}
	bg := []string{
		"GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC",
		"GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC",
	}
	results, err := Enrichment(fg, bg, 6, 2)
	if err != nil {
		t.Fatal(err)
	}
	if len(results) == 0 {
		t.Fatal("no results")
	}
	top := results[0]
	if top.Kmer != "TATAAA" {
		t.Errorf("top k-mer = %s (z=%v), want TATAAA; all: %+v", top.Kmer, top.Z, results)
	}
	if top.FGCount != 6 || top.BGCount != 0 {
		t.Errorf("top counts fg/bg = %d/%d, want 6/0", top.FGCount, top.BGCount)
	}
	// Sorted by z descending.
	for i := 1; i < len(results); i++ {
		if results[i].Z > results[i-1].Z {
			t.Errorf("results not sorted by z: %+v", results)
		}
	}
}

func TestEnrichmentErrors(t *testing.T) {
	if _, err := Enrichment(nil, []string{"ACGT"}, 2, 1); err == nil {
		t.Error("expected error for empty foreground")
	}
	if _, err := Enrichment([]string{"ACGT"}, nil, 2, 1); err == nil {
		t.Error("expected error for empty background")
	}
	if _, err := Enrichment([]string{"ACGT"}, []string{"ACGT"}, 2, 0); err == nil {
		t.Error("expected error for minCount 0")
	}
	if _, err := Enrichment([]string{"AC"}, []string{"ACGT"}, 6, 1); err == nil {
		t.Error("expected error when k exceeds sequence length")
	}
}
