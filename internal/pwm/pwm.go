// Package pwm builds and scores position weight matrices.
//
// Terminology follows Stormo (2000): a position frequency matrix (PFM)
// holds counts of each base per column; normalising gives a position
// probability matrix (PPM); the log-odds (PSSM) score of a base is
// log2(p / bg) where bg is the background probability of that base.
// Column order everywhere is A, C, G, T.
//
// The information content of a column is the relative entropy
// sum_b p_b * log2(p_b / bg_b), in bits (Schneider & Stephens, 1990).
// With a uniform background a perfectly conserved column has 2 bits and
// a uniform column has 0 bits.
//
// The ambiguous base N scores 0 at every position: its likelihood ratio is
// sum_b bg_b * (p_b / bg_b) = sum_b p_b = 1, so log2(1) = 0.
package pwm

import (
	"fmt"
	"math"
	"strings"

	"dna-motif-scanner/internal/fasta"
)

// Background is a probability distribution over A, C, G, T.
type Background [4]float64

// UniformBackground returns 0.25 for every base.
func UniformBackground() Background {
	return Background{0.25, 0.25, 0.25, 0.25}
}

// BackgroundFromSequences estimates base frequencies from sequences with
// add-one smoothing: bg_b = (count_b + 1) / (total + 4). N bases are
// ignored. Smoothing keeps every background probability strictly positive.
func BackgroundFromSequences(seqs []string) (Background, error) {
	var counts [4]float64
	total := 0.0
	for _, s := range seqs {
		for i := 0; i < len(s); i++ {
			if idx := fasta.BaseIndex(s[i]); idx >= 0 {
				counts[idx]++
				total++
			}
		}
	}
	if total == 0 {
		return Background{}, fmt.Errorf("pwm: no ACGT bases to estimate background from")
	}
	var bg Background
	for i := range bg {
		bg[i] = (counts[i] + 1) / (total + 4)
	}
	return bg, nil
}

// Validate checks that a background is a proper distribution.
func (bg Background) Validate() error {
	sum := 0.0
	for i, p := range bg {
		if p <= 0 || math.IsNaN(p) || math.IsInf(p, 0) {
			return fmt.Errorf("pwm: background[%d] = %v, must be > 0", i, p)
		}
		sum += p
	}
	if math.Abs(sum-1) > 1e-6 {
		return fmt.Errorf("pwm: background sums to %v, must sum to 1", sum)
	}
	return nil
}

// PWM is a position weight matrix with its probability and log-odds forms.
type PWM struct {
	Name        string
	Prob        [][]float64 // [column][base ACGT], rows sum to 1
	LogOdds     [][]float64 // [column][base ACGT], log2(p/bg)
	Background  Background
	Pseudocount float64 // pseudocount used when built from counts; 0 if built from probabilities
}

// Width returns the number of columns.
func (m *PWM) Width() int { return len(m.Prob) }

// Build constructs a PWM from a PFM (counts per column, [column][ACGT])
// using p_b = (count_b + pc) / (columnTotal + 4*pc). pc must be > 0 so
// that zero counts do not produce -inf log-odds.
func Build(name string, counts [][]float64, bg Background, pseudocount float64) (*PWM, error) {
	if err := bg.Validate(); err != nil {
		return nil, err
	}
	if pseudocount <= 0 {
		return nil, fmt.Errorf("pwm: pseudocount must be > 0, got %v", pseudocount)
	}
	if len(counts) == 0 {
		return nil, fmt.Errorf("pwm: PFM has no columns")
	}
	probs := make([][]float64, len(counts))
	for c, col := range counts {
		if len(col) != 4 {
			return nil, fmt.Errorf("pwm: PFM column %d has %d entries, want 4 (A C G T)", c+1, len(col))
		}
		total := 0.0
		for _, v := range col {
			if v < 0 || math.IsNaN(v) {
				return nil, fmt.Errorf("pwm: PFM column %d has invalid count %v", c+1, v)
			}
			total += v
		}
		if total == 0 {
			return nil, fmt.Errorf("pwm: PFM column %d has zero total count", c+1)
		}
		probs[c] = make([]float64, 4)
		for b := range col {
			probs[c][b] = (col[b] + pseudocount) / (total + 4*pseudocount)
		}
	}
	m, err := FromProbabilities(name, probs, bg)
	if err != nil {
		return nil, err
	}
	m.Pseudocount = pseudocount
	return m, nil
}

// FromProbabilities constructs a PWM from a PPM. Each column must have 4
// non-negative entries with a positive sum; columns are normalised to sum
// to 1. Zero probabilities are allowed and yield -inf log-odds for that
// base, so prefer Build (with pseudocounts) for count-derived motifs.
func FromProbabilities(name string, probs [][]float64, bg Background) (*PWM, error) {
	if err := bg.Validate(); err != nil {
		return nil, err
	}
	if len(probs) == 0 {
		return nil, fmt.Errorf("pwm: probability matrix has no columns")
	}
	m := &PWM{Name: name, Background: bg}
	m.Prob = make([][]float64, len(probs))
	m.LogOdds = make([][]float64, len(probs))
	for c, col := range probs {
		if len(col) != 4 {
			return nil, fmt.Errorf("pwm: column %d has %d entries, want 4 (A C G T)", c+1, len(col))
		}
		sum := 0.0
		for _, v := range col {
			if v < 0 || math.IsNaN(v) || math.IsInf(v, 0) {
				return nil, fmt.Errorf("pwm: column %d has invalid probability %v", c+1, v)
			}
			sum += v
		}
		if sum == 0 {
			return nil, fmt.Errorf("pwm: column %d probabilities sum to zero", c+1)
		}
		m.Prob[c] = make([]float64, 4)
		m.LogOdds[c] = make([]float64, 4)
		for b := range col {
			p := col[b] / sum
			m.Prob[c][b] = p
			m.LogOdds[c][b] = math.Log2(p / bg[b])
		}
	}
	return m, nil
}

// Score returns the log-odds score of seq, which must have the motif's
// width. N contributes 0 (see package comment). Any other invalid base is
// an error.
func (m *PWM) Score(seq string) (float64, error) {
	if len(seq) != m.Width() {
		return 0, fmt.Errorf("pwm: sequence length %d != motif width %d", len(seq), m.Width())
	}
	score := 0.0
	for i := 0; i < len(seq); i++ {
		if seq[i] == 'N' {
			continue
		}
		idx := fasta.BaseIndex(seq[i])
		if idx < 0 {
			return 0, fmt.Errorf("pwm: invalid base %q at position %d", rune(seq[i]), i+1)
		}
		score += m.LogOdds[i][idx]
	}
	return score, nil
}

// InformationContent returns the per-column information content in bits.
func (m *PWM) InformationContent() []float64 {
	ic := make([]float64, m.Width())
	for c, col := range m.Prob {
		sum := 0.0
		for b, p := range col {
			if p > 0 {
				sum += p * math.Log2(p/m.Background[b])
			}
		}
		ic[c] = sum
	}
	return ic
}

// TotalInformationContent returns the sum of per-column IC, in bits.
func (m *PWM) TotalInformationContent() float64 {
	total := 0.0
	for _, v := range m.InformationContent() {
		total += v
	}
	return total
}

// Consensus returns the most probable base per column (ties break toward
// A, then C, then G, then T).
func (m *PWM) Consensus() string {
	var b strings.Builder
	for _, col := range m.Prob {
		best := 0
		for i := 1; i < 4; i++ {
			if col[i] > col[best] {
				best = i
			}
		}
		b.WriteByte("ACGT"[best])
	}
	return b.String()
}

// MaxScore is the score of the consensus sequence.
func (m *PWM) MaxScore() float64 {
	total := 0.0
	for _, col := range m.LogOdds {
		best := col[0]
		for _, v := range col[1:] {
			if v > best {
				best = v
			}
		}
		total += best
	}
	return total
}

// MinScore is the lowest achievable score.
func (m *PWM) MinScore() float64 {
	total := 0.0
	for _, col := range m.LogOdds {
		worst := col[0]
		for _, v := range col[1:] {
			if v < worst {
				worst = v
			}
		}
		total += worst
	}
	return total
}

// RelativeScore maps a score onto [0, 1]: (score-min)/(max-min).
// A degenerate motif with max == min maps every score to 1.
func (m *PWM) RelativeScore(score float64) float64 {
	max, min := m.MaxScore(), m.MinScore()
	if max == min {
		return 1
	}
	return (score - min) / (max - min)
}

// ReverseComplement returns the PWM for the opposite strand: columns are
// reversed, bases complemented (A<->T, C<->G), and the background is
// complemented as well. Complementing the background matters for
// non-uniform backgrounds: it keeps the identity
// rc.Score(s) == m.Score(reverseComplement(s)) exact for any background.
func (m *PWM) ReverseComplement() *PWM {
	w := m.Width()
	probs := make([][]float64, w)
	comp := [4]int{3, 2, 1, 0} // A->T, C->G, G->C, T->A in ACGT indexing
	for i := 0; i < w; i++ {
		src := m.Prob[w-1-i]
		probs[i] = make([]float64, 4)
		for b := 0; b < 4; b++ {
			probs[i][b] = src[comp[b]]
		}
	}
	var rcBg Background
	for b := 0; b < 4; b++ {
		rcBg[b] = m.Background[comp[b]]
	}
	rc, err := FromProbabilities(m.Name, probs, rcBg)
	if err != nil {
		// Probabilities came from a valid PWM, so this cannot fail.
		panic(err)
	}
	rc.Pseudocount = m.Pseudocount
	return rc
}
