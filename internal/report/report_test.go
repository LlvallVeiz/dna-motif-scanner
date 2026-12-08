package report

import (
	"encoding/json"
	"strings"
	"testing"

	"dna-motif-scanner/internal/discovery"
	"dna-motif-scanner/internal/pwm"
	"dna-motif-scanner/internal/scan"
)

func sampleHits() []scan.Hit {
	return []scan.Hit{
		{SeqID: "prom1", Start: 21, End: 26, Strand: "+", Matched: "TATAAA", Score: 10.5, RelScore: 0.95, PValue: 0.001},
		{SeqID: "prom1", Start: 57, End: 62, Strand: "-", Matched: "TATAAA", Score: 10.5, RelScore: 0.95, PValue: 0.001},
	}
}

func TestHitsTSV(t *testing.T) {
	var b strings.Builder
	if err := HitsTSV(&b, sampleHits()); err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSpace(b.String()), "\n")
	if len(lines) != 3 {
		t.Fatalf("got %d lines, want header + 2", len(lines))
	}
	if lines[0] != "seq_id\tstart\tend\tstrand\tmatched\tscore\trel_score\tp_value" {
		t.Errorf("header = %q", lines[0])
	}
	if !strings.Contains(lines[1], "prom1\t21\t26\t+\tTATAAA") {
		t.Errorf("row 1 = %q", lines[1])
	}
}

func TestHitsJSON(t *testing.T) {
	var b strings.Builder
	if err := HitsJSON(&b, sampleHits()); err != nil {
		t.Fatal(err)
	}
	var decoded []scan.Hit
	if err := json.Unmarshal([]byte(b.String()), &decoded); err != nil {
		t.Fatalf("invalid JSON: %v", err)
	}
	if len(decoded) != 2 || decoded[0].Matched != "TATAAA" || decoded[1].Strand != "-" {
		t.Errorf("decoded = %+v", decoded)
	}
	// Empty hits must encode as [], not null.
	b.Reset()
	if err := HitsJSON(&b, nil); err != nil {
		t.Fatal(err)
	}
	if strings.TrimSpace(b.String()) != "[]" {
		t.Errorf("empty JSON = %q, want []", b.String())
	}
}

func TestHitsTextAndDispatch(t *testing.T) {
	var b strings.Builder
	if err := HitsText(&b, sampleHits()); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(b.String(), "prom1:21-26 (+) TATAAA") {
		t.Errorf("text = %q", b.String())
	}
	b.Reset()
	if err := HitsText(&b, nil); err != nil {
		t.Fatal(err)
	}
	if strings.TrimSpace(b.String()) != "no hits" {
		t.Errorf("empty text = %q", b.String())
	}
	if err := WriteHits(&b, nil, "yaml"); err == nil {
		t.Error("expected error for unknown format")
	}
	for _, format := range []string{"tsv", "json", "text"} {
		b.Reset()
		if err := WriteHits(&b, sampleHits(), format); err != nil {
			t.Errorf("format %s: %v", format, err)
		}
		if b.Len() == 0 {
			t.Errorf("format %s produced no output", format)
		}
	}
}

func TestPWMText(t *testing.T) {
	m, err := pwm.Build("TATA", [][]float64{{1, 0, 0, 19}, {19, 0, 0, 1}}, pwm.UniformBackground(), 0.5)
	if err != nil {
		t.Fatal(err)
	}
	var b strings.Builder
	if err := PWMText(&b, m); err != nil {
		t.Fatal(err)
	}
	out := b.String()
	for _, want := range []string{"motif: TATA", "width: 2", "consensus: TA", "total information content:", "max score:", "log-odds matrix"} {
		if !strings.Contains(out, want) {
			t.Errorf("PWMText missing %q\n%s", want, out)
		}
	}
}

func TestEnrichmentFormats(t *testing.T) {
	results := []discovery.Result{
		{Kmer: "TATAAA", FGCount: 3, BGCount: 0, FGFreq: 0.05, BGFreq: 0.001, Expected: 0.06, Fold: 50, Z: 12},
	}
	var b strings.Builder
	if err := EnrichmentTSV(&b, results); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(b.String(), "kmer\tfg_count") || !strings.Contains(b.String(), "TATAAA\t3\t0") {
		t.Errorf("TSV = %q", b.String())
	}
	b.Reset()
	if err := WriteEnrichment(&b, results, "json"); err != nil {
		t.Fatal(err)
	}
	var decoded []discovery.Result
	if err := json.Unmarshal([]byte(b.String()), &decoded); err != nil {
		t.Fatalf("invalid JSON: %v", err)
	}
	if err := WriteEnrichment(&b, results, "text"); err == nil {
		t.Error("expected error for text enrichment format")
	}
}
