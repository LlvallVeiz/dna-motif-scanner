// Package stats computes p-values for PWM scores under an iid background
// model: p(s) = P(score >= s) for a random sequence of the motif's width
// drawn from the background distribution.
//
// The score distribution is built by dynamic programming over discretised
// log-odds scores, the approach used by FIMO (Grant, Bailey & Noble,
// 2011): each column's four log-odds values are scaled by a constant and
// rounded to integers, then convolved column by column. With the default
// scale of 1000 the discretisation error per column is at most 0.0005
// bits, far below the gaps that matter for thresholding.
package stats

import (
	"fmt"
	"math"

	"dna-motif-scanner/internal/pwm"
)

// DefaultScale is the discretisation scale used when none is given.
const DefaultScale = 1000

// Distribution is the discretised distribution of total PWM scores.
type Distribution struct {
	Scale int
	Min   int       // discretised score corresponding to Probs[0]
	Probs []float64 // Probs[i] = P(discretised score = Min + i)
}

// BuildDistribution convolves the per-column discretised score
// distributions of m under m's background. scale must be >= 1.
func BuildDistribution(m *pwm.PWM, scale int) (*Distribution, error) {
	if scale < 1 {
		return nil, fmt.Errorf("stats: scale must be >= 1, got %d", scale)
	}
	if m.Width() == 0 {
		return nil, fmt.Errorf("stats: motif has width 0")
	}
	// dp maps discretised score -> probability; track the offset.
	dp := []float64{1.0}
	offset := 0
	for _, col := range m.LogOdds {
		intScores := make([]int, 4)
		colMin, colMax := math.MaxInt, math.MinInt
		for b := 0; b < 4; b++ {
			v := col[b]
			if math.IsInf(v, -1) {
				// A zero-probability base: clamp to a very low score so
				// it still occupies probability mass at the bottom.
				intScores[b] = -100 * scale
			} else {
				intScores[b] = int(math.Round(v * float64(scale)))
			}
			if intScores[b] < colMin {
				colMin = intScores[b]
			}
			if intScores[b] > colMax {
				colMax = intScores[b]
			}
		}
		next := make([]float64, len(dp)+colMax-colMin)
		for i, p := range dp {
			if p == 0 {
				continue
			}
			for b := 0; b < 4; b++ {
				next[i+intScores[b]-colMin] += p * m.Background[b]
			}
		}
		offset += colMin
		dp = next
	}
	return &Distribution{Scale: scale, Min: offset, Probs: dp}, nil
}

// PValue returns P(score >= s) under the background model. The query score
// is discretised with the same rounding as the distribution.
func (d *Distribution) PValue(score float64) float64 {
	if math.IsInf(score, -1) {
		return 1
	}
	threshold := int(math.Round(score * float64(d.Scale)))
	idx := threshold - d.Min
	if idx <= 0 {
		return 1
	}
	if idx >= len(d.Probs) {
		return 0
	}
	sum := 0.0
	for _, p := range d.Probs[idx:] {
		sum += p
	}
	return sum
}

// TotalProbability returns the sum of all probabilities (should be 1).
func (d *Distribution) TotalProbability() float64 {
	sum := 0.0
	for _, p := range d.Probs {
		sum += p
	}
	return sum
}

// PValue is a convenience wrapper: build the distribution at DefaultScale
// and evaluate it.
func PValue(m *pwm.PWM, score float64) (float64, error) {
	d, err := BuildDistribution(m, DefaultScale)
	if err != nil {
		return 0, err
	}
	return d.PValue(score), nil
}
