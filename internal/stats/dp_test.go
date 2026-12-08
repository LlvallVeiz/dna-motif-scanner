package stats

import (
	"math"
	"testing"

	"dna-motif-scanner/internal/pwm"
)

// integerMotif has log-odds that are exact integers, so the discretised DP
// must agree with brute-force enumeration to within floating-point noise:
//
//	col1 probs [.5,.25,.125,.125] -> log-odds [1, 0, -1, -1]
//	col2 probs [.25,.5,.125,.125] -> log-odds [0, 1, -1, -1]
//	col3 probs [.125,.125,.5,.25] -> log-odds [-1, -1, 1, 0]
func integerMotif(t *testing.T) *pwm.PWM {
	t.Helper()
	m, err := pwm.FromProbabilities("int", [][]float64{
		{0.5, 0.25, 0.125, 0.125},
		{0.25, 0.5, 0.125, 0.125},
		{0.125, 0.125, 0.5, 0.25},
	}, pwm.UniformBackground())
	if err != nil {
		t.Fatal(err)
	}
	return m
}

// bruteForcePValue enumerates all 4^width sequences exactly.
func bruteForcePValue(m *pwm.PWM, threshold float64) float64 {
	w := m.Width()
	total := 0.0
	var rec func(pos int, score, prob float64)
	rec = func(pos int, score, prob float64) {
		if pos == w {
			if score >= threshold-1e-12 {
				total += prob
			}
			return
		}
		for b := 0; b < 4; b++ {
			rec(pos+1, score+m.LogOdds[pos][b], prob*m.Background[b])
		}
	}
	rec(0, 0, 1)
	return total
}

func TestDPMatchesBruteForceWidth3(t *testing.T) {
	m := integerMotif(t)
	dist, err := BuildDistribution(m, DefaultScale)
	if err != nil {
		t.Fatalf("BuildDistribution: %v", err)
	}
	// Scores range from -3 to +3 in integer steps.
	for s := -3.0; s <= 3.0; s++ {
		got := dist.PValue(s)
		want := bruteForcePValue(m, s)
		if math.Abs(got-want) > 1e-9 {
			t.Errorf("PValue(%v) = %v, brute force %v", s, got, want)
		}
	}
}

func TestDPHandValues(t *testing.T) {
	m := integerMotif(t)
	dist, _ := BuildDistribution(m, DefaultScale)
	// Max score 3 is achieved only by ACG: probability (1/4)^3 = 1/64.
	if got := dist.PValue(3); math.Abs(got-1.0/64) > 1e-12 {
		t.Errorf("PValue(3) = %v, want 1/64", got)
	}
	// P(score >= min) = 1; P(score > max) = 0.
	if got := dist.PValue(-3); got != 1 {
		t.Errorf("PValue(-3) = %v, want 1", got)
	}
	if got := dist.PValue(3.5); got != 0 {
		t.Errorf("PValue(3.5) = %v, want 0", got)
	}
	// Score 2: sequences ACG(3) plus those summing to 2: ACT (1+1+0),
	// AAG (1+0+1), CCG (0+1+1) -> 4 sequences -> 4/64.
	if got := dist.PValue(2); math.Abs(got-4.0/64) > 1e-12 {
		t.Errorf("PValue(2) = %v, want 4/64", got)
	}
}

func TestDistributionSumsToOne(t *testing.T) {
	m := integerMotif(t)
	for _, scale := range []int{1, 10, 1000, 10000} {
		dist, err := BuildDistribution(m, scale)
		if err != nil {
			t.Fatalf("scale %d: %v", scale, err)
		}
		if got := dist.TotalProbability(); math.Abs(got-1) > 1e-9 {
			t.Errorf("scale %d: total probability %v, want 1", scale, got)
		}
	}
	if _, err := BuildDistribution(m, 0); err == nil {
		t.Error("expected error for scale 0")
	}
}

func TestPValueMonotonicAndRealMotif(t *testing.T) {
	// A realistic TATA-like motif: p-values must decrease as score rises,
	// and the consensus p-value must be small but positive.
	m, err := pwm.Build("TATA", [][]float64{
		{1, 0, 0, 19}, {19, 0, 0, 1}, {1, 0, 0, 19},
		{10, 0, 0, 10}, {19, 0, 0, 1}, {17, 1, 1, 1},
	}, pwm.UniformBackground(), 0.5)
	if err != nil {
		t.Fatal(err)
	}
	dist, err := BuildDistribution(m, DefaultScale)
	if err != nil {
		t.Fatal(err)
	}
	prev := 1.0
	for s := m.MinScore(); s <= m.MaxScore(); s += 0.5 {
		p := dist.PValue(s)
		if p > prev+1e-12 {
			t.Errorf("p-value increased at score %v: %v > %v", s, p, prev)
		}
		prev = p
	}
	pMax := dist.PValue(m.MaxScore())
	if pMax <= 0 || pMax > 0.01 {
		t.Errorf("consensus p-value = %v, want in (0, 0.01]", pMax)
	}
	// DP vs brute force on the realistic motif too (width 6 -> 4096 seqs);
	// discretisation at scale 1000 may shift mass slightly, so allow 5e-3.
	for _, s := range []float64{0, 4, 8, m.MaxScore()} {
		got := dist.PValue(s)
		want := bruteForcePValue(m, s)
		if math.Abs(got-want) > 5e-3 {
			t.Errorf("score %v: DP %v vs brute force %v", s, got, want)
		}
	}
}
