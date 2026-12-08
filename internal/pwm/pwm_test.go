package pwm

import (
	"math"
	"testing"
)

func approx(t *testing.T, name string, got, want, tol float64) {
	t.Helper()
	if math.Abs(got-want) > tol {
		t.Errorf("%s = %v, want %v (tol %v)", name, got, want, tol)
	}
}

// Hand calculation: column probabilities [0.5, 0.25, 0.125, 0.125] against
// a uniform background give log-odds [log2(2), log2(1), log2(0.5),
// log2(0.5)] = [1, 0, -1, -1].
func TestLogOddsHandCalculation(t *testing.T) {
	m, err := FromProbabilities("one", [][]float64{{0.5, 0.25, 0.125, 0.125}}, UniformBackground())
	if err != nil {
		t.Fatalf("FromProbabilities: %v", err)
	}
	want := []float64{1, 0, -1, -1}
	for b := 0; b < 4; b++ {
		approx(t, "logodds", m.LogOdds[0][b], want[b], 1e-12)
	}
	for seq, wantScore := range map[string]float64{"A": 1, "C": 0, "G": -1, "T": -1, "N": 0} {
		got, err := m.Score(seq)
		if err != nil {
			t.Fatalf("Score(%s): %v", seq, err)
		}
		approx(t, "Score("+seq+")", got, wantScore, 1e-12)
	}
}

// Counts [3,1,0,0] with pseudocount 1 give probabilities
// [(3+1)/8, (1+1)/8, (0+1)/8, (0+1)/8] = [0.5, 0.25, 0.125, 0.125].
func TestBuildPseudocount(t *testing.T) {
	m, err := Build("pc", [][]float64{{3, 1, 0, 0}}, UniformBackground(), 1)
	if err != nil {
		t.Fatalf("Build: %v", err)
	}
	want := []float64{0.5, 0.25, 0.125, 0.125}
	for b := 0; b < 4; b++ {
		approx(t, "prob", m.Prob[0][b], want[b], 1e-12)
	}
	if m.Pseudocount != 1 {
		t.Errorf("Pseudocount = %v, want 1", m.Pseudocount)
	}
}

func TestInformationContent(t *testing.T) {
	// Perfectly conserved column: 1 * log2(1/0.25) = 2 bits.
	perfect, _ := FromProbabilities("p", [][]float64{{1, 0, 0, 0}}, UniformBackground())
	approx(t, "IC perfect", perfect.InformationContent()[0], 2, 1e-12)
	// Uniform column: 0 bits.
	uniform, _ := FromProbabilities("u", [][]float64{{0.25, 0.25, 0.25, 0.25}}, UniformBackground())
	approx(t, "IC uniform", uniform.InformationContent()[0], 0, 1e-12)
	// Half A / half C: 0.5*log2(2) + 0.5*log2(2) = 1 bit.
	half, _ := FromProbabilities("h", [][]float64{{0.5, 0.5, 0, 0}}, UniformBackground())
	approx(t, "IC half", half.InformationContent()[0], 1, 1e-12)
	// Total IC sums columns.
	two, _ := FromProbabilities("t", [][]float64{{1, 0, 0, 0}, {0.25, 0.25, 0.25, 0.25}}, UniformBackground())
	approx(t, "total IC", two.TotalInformationContent(), 2, 1e-12)
}

func TestConsensusAndScoreRange(t *testing.T) {
	m, err := FromProbabilities("tata", [][]float64{
		{0.05, 0.05, 0.05, 0.85},
		{0.85, 0.05, 0.05, 0.05},
		{0.05, 0.05, 0.05, 0.85},
		{0.5, 0.05, 0.05, 0.4},
		{0.85, 0.05, 0.05, 0.05},
		{0.85, 0.05, 0.05, 0.05},
	}, UniformBackground())
	if err != nil {
		t.Fatalf("FromProbabilities: %v", err)
	}
	if got := m.Consensus(); got != "TATAAA" {
		t.Errorf("Consensus = %s, want TATAAA", got)
	}
	maxScore, err := m.Score("TATAAA")
	if err != nil {
		t.Fatal(err)
	}
	approx(t, "MaxScore == Score(consensus)", m.MaxScore(), maxScore, 1e-12)
	approx(t, "RelativeScore(max)", m.RelativeScore(m.MaxScore()), 1, 1e-12)
	approx(t, "RelativeScore(min)", m.RelativeScore(m.MinScore()), 0, 1e-12)
	// Hand value: 5 columns of log2(0.85/0.25) + 1 column of log2(0.5/0.25).
	want := 5*math.Log2(0.85/0.25) + math.Log2(2)
	approx(t, "MaxScore hand value", m.MaxScore(), want, 1e-9)
}

func TestReverseComplementScoreEquality(t *testing.T) {
	m, err := FromProbabilities("m", [][]float64{
		{0.7, 0.1, 0.1, 0.1},
		{0.1, 0.6, 0.2, 0.1},
		{0.1, 0.1, 0.3, 0.5},
	}, UniformBackground())
	if err != nil {
		t.Fatal(err)
	}
	rc := m.ReverseComplement()
	// rc.Score(seq) must equal m.Score(revcomp(seq)) for every seq.
	seqs := []string{"ACG", "TTT", "GCA", "AAC", "CGT", "TGA"}
	revcomps := map[string]string{"ACG": "CGT", "TTT": "AAA", "GCA": "TGC", "AAC": "GTT", "CGT": "ACG", "TGA": "TCA"}
	for _, s := range seqs {
		a, err := rc.Score(s)
		if err != nil {
			t.Fatal(err)
		}
		b, err := m.Score(revcomps[s])
		if err != nil {
			t.Fatal(err)
		}
		approx(t, "rc score "+s, a, b, 1e-12)
	}
	// Consensus of the RC is the revcomp of the consensus: m consensus is
	// ACG (0.7 A, 0.6 C, 0.5 T? no: column 3 max is T=0.5) -> ACT; revcomp
	// of ACT is AGT.
	if got := m.Consensus(); got != "ACT" {
		t.Errorf("Consensus = %s, want ACT", got)
	}
	if got := rc.Consensus(); got != "AGT" {
		t.Errorf("RC consensus = %s, want AGT", got)
	}
	approx(t, "RC max score", rc.MaxScore(), m.MaxScore(), 1e-12)
	approx(t, "RC total IC", rc.TotalInformationContent(), m.TotalInformationContent(), 1e-12)
}

func TestReverseComplementAsymmetricBackground(t *testing.T) {
	// With a non-uniform background the RC PWM must complement the
	// background too, or rc.Score(s) != m.Score(revcomp(s)) and relative
	// scores can exceed 1.
	bg := Background{0.5, 0.2, 0.1, 0.2}
	m, err := FromProbabilities("m", [][]float64{
		{0.7, 0.1, 0.1, 0.1},
		{0.1, 0.6, 0.2, 0.1},
		{0.1, 0.1, 0.3, 0.5},
	}, bg)
	if err != nil {
		t.Fatal(err)
	}
	rc := m.ReverseComplement()
	if rc.Background != (Background{0.2, 0.1, 0.2, 0.5}) {
		t.Errorf("RC background = %v, want complemented %v", rc.Background, Background{0.2, 0.1, 0.2, 0.5})
	}
	revcomps := map[string]string{"ACG": "CGT", "TTT": "AAA", "GCA": "TGC", "AAC": "GTT"}
	for s, rev := range revcomps {
		a, err := rc.Score(s)
		if err != nil {
			t.Fatal(err)
		}
		b, err := m.Score(rev)
		if err != nil {
			t.Fatal(err)
		}
		approx(t, "asymmetric rc score "+s, a, b, 1e-12)
	}
	approx(t, "asymmetric RC max score", rc.MaxScore(), m.MaxScore(), 1e-12)
}

func TestBackgroundFromSequences(t *testing.T) {
	// "AAAA" + "CCCC": counts A=4, C=4, G=0, T=0, total 8.
	// Smoothed: A=(4+1)/12, C=5/12, G=1/12, T=1/12.
	bg, err := BackgroundFromSequences([]string{"AAAA", "CCCC", "NNNN"})
	if err != nil {
		t.Fatalf("BackgroundFromSequences: %v", err)
	}
	want := Background{5.0 / 12, 5.0 / 12, 1.0 / 12, 1.0 / 12}
	for i := 0; i < 4; i++ {
		approx(t, "bg", bg[i], want[i], 1e-12)
	}
	if _, err := BackgroundFromSequences([]string{"NNNN"}); err == nil {
		t.Error("expected error for all-N sequences")
	}
	if _, err := BackgroundFromSequences(nil); err == nil {
		t.Error("expected error for no sequences")
	}
}

func TestBuildErrors(t *testing.T) {
	tests := []struct {
		name   string
		counts [][]float64
		pc     float64
	}{
		{"zero pseudocount", [][]float64{{1, 1, 1, 1}}, 0},
		{"negative pseudocount", [][]float64{{1, 1, 1, 1}}, -1},
		{"no columns", nil, 0.5},
		{"short column", [][]float64{{1, 1, 1}}, 0.5},
		{"negative count", [][]float64{{1, -1, 1, 1}}, 0.5},
		{"zero total column", [][]float64{{0, 0, 0, 0}}, 0.5},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := Build("x", tt.counts, UniformBackground(), tt.pc); err == nil {
				t.Error("expected error")
			}
		})
	}
	if _, err := Build("x", [][]float64{{1, 1, 1, 1}}, Background{0.5, 0.5, 0.5, 0.5}, 0.5); err == nil {
		t.Error("expected error for background not summing to 1")
	}
}

func TestScoreErrors(t *testing.T) {
	m, _ := FromProbabilities("m", [][]float64{{0.5, 0.25, 0.125, 0.125}}, UniformBackground())
	if _, err := m.Score("AA"); err == nil {
		t.Error("expected length error")
	}
	if _, err := m.Score("X"); err == nil {
		t.Error("expected invalid base error")
	}
	// Zero-probability base scores -inf, which is representable.
	z, _ := FromProbabilities("z", [][]float64{{1, 0, 0, 0}}, UniformBackground())
	s, err := z.Score("C")
	if err != nil {
		t.Fatal(err)
	}
	if !math.IsInf(s, -1) {
		t.Errorf("Score(C) = %v, want -inf", s)
	}
}
