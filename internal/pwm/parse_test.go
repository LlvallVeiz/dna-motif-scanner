package pwm

import (
	"strings"
	"testing"
)

func TestParseMotifJSONCounts(t *testing.T) {
	data := []byte(`{"name": "TATA", "counts": [[1,0,0,19],[19,0,0,1]]}`)
	m, err := ParseMotifJSON(data, UniformBackground(), 0.5)
	if err != nil {
		t.Fatalf("ParseMotifJSON: %v", err)
	}
	if m.Name != "TATA" || m.Width() != 2 {
		t.Errorf("name/width = %q/%d", m.Name, m.Width())
	}
	if got := m.Consensus(); got != "TA" {
		t.Errorf("Consensus = %s, want TA", got)
	}
	// Column 1: T prob = (19+0.5)/(20+2) = 19.5/22.
	approx(t, "prob T col1", m.Prob[0][3], 19.5/22, 1e-12)
}

func TestParseMotifJSONProbabilities(t *testing.T) {
	data := []byte(`{"name": "X", "pwm": [[0.5,0.25,0.125,0.125]]}`)
	m, err := ParseMotifJSON(data, UniformBackground(), 0.5)
	if err != nil {
		t.Fatalf("ParseMotifJSON: %v", err)
	}
	approx(t, "logodds A", m.LogOdds[0][0], 1, 1e-12)
	// Columns are normalised: [2,1,0.5,0.5] behaves like [0.5,0.25,...].
	m2, err := ParseMotifJSON([]byte(`{"pwm": [[2,1,0.5,0.5]]}`), UniformBackground(), 0.5)
	if err != nil {
		t.Fatalf("ParseMotifJSON unnormalised: %v", err)
	}
	approx(t, "normalised logodds A", m2.LogOdds[0][0], 1, 1e-12)
	if m2.Name != "motif" {
		t.Errorf("default name = %q, want motif", m2.Name)
	}
}

func TestParseMotifJSONErrors(t *testing.T) {
	tests := []struct {
		name string
		data string
	}{
		{"not json", "hello"},
		{"neither counts nor pwm", `{"name": "x"}`},
		{"both counts and pwm", `{"counts": [[1,1,1,1]], "pwm": [[0.25,0.25,0.25,0.25]]}`},
		{"empty counts", `{"counts": []}`},
		{"bad column width", `{"counts": [[1,1,1]]}`},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := ParseMotifJSON([]byte(tt.data), UniformBackground(), 0.5); err == nil {
				t.Error("expected error")
			}
		})
	}
}

const memeSample = `MEME version 4

ALPHABET= ACGT

Background letter frequencies (from uniform background):
A 0.25000 C 0.25000 G 0.25000 T 0.25000

MOTIF TATA TATA-box
letter-probability matrix: alength= 4 w= 3 nsites= 20 E= 1.0e-05
 0.050000 0.050000 0.050000 0.850000
 0.850000 0.050000 0.050000 0.050000
 0.050000 0.050000 0.050000 0.850000

MOTIF EBOX
letter-probability matrix: alength= 4 w= 2 nsites= 10 E= 1.0e-03
 0.100000 0.700000 0.100000 0.100000
 0.700000 0.100000 0.100000 0.100000
`

func TestParseMEME(t *testing.T) {
	motifs, err := ParseMEME(strings.NewReader(memeSample), UniformBackground())
	if err != nil {
		t.Fatalf("ParseMEME: %v", err)
	}
	if len(motifs) != 2 {
		t.Fatalf("got %d motifs, want 2", len(motifs))
	}
	if motifs[0].Name != "TATA" || motifs[0].Width() != 3 {
		t.Errorf("motif 0 = %q width %d", motifs[0].Name, motifs[0].Width())
	}
	if got := motifs[0].Consensus(); got != "TAT" {
		t.Errorf("consensus = %s, want TAT", got)
	}
	if got := motifs[1].Consensus(); got != "CA" {
		t.Errorf("consensus = %s, want CA", got)
	}
}

func TestParseMEMEErrors(t *testing.T) {
	tests := []struct {
		name string
		data string
	}{
		{"no motifs", "MEME version 4\n"},
		{"matrix before MOTIF", "letter-probability matrix: alength= 4 w= 1\n0.25 0.25 0.25 0.25\n"},
		{"truncated matrix", "MOTIF X\nletter-probability matrix: alength= 4 w= 2\n0.25 0.25 0.25 0.25\n"},
		{"row with 3 fields", "MOTIF X\nletter-probability matrix: alength= 4 w= 1\n0.25 0.25 0.25\n"},
		{"protein alphabet", "MOTIF X\nletter-probability matrix: alength= 20 w= 1\n0.25 0.25 0.25 0.25\n"},
		{"missing w", "MOTIF X\nletter-probability matrix: alength= 4\n0.25 0.25 0.25 0.25\n"},
		{"non-numeric row", "MOTIF X\nletter-probability matrix: alength= 4 w= 1\na b c d\n"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := ParseMEME(strings.NewReader(tt.data), UniformBackground()); err == nil {
				t.Error("expected error")
			}
		})
	}
}
