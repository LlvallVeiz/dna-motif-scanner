// Package discovery implements a deliberately simple, exploratory k-mer
// enrichment analysis: k-mers are counted in a foreground set and a
// background set, and each k-mer gets a fold enrichment and a Poisson
// z-score against its background expectation.
//
// This is a first-pass heuristic in the spirit of early motif finders
// (Staden, 1989), not a replacement for expectation-maximisation methods
// such as MEME (Bailey & Elkan, 1994): it ignores positional correlations
// between neighbouring k-mers and applies no multiple-testing correction.
// Treat the ranking as a shortlist for follow-up, not as significance.
package discovery

import (
	"fmt"
	"math"
	"sort"

	"dna-motif-scanner/internal/iupac"
)

// Result is the enrichment summary for one canonical k-mer.
type Result struct {
	Kmer     string  `json:"kmer"`
	FGCount  int     `json:"fg_count"`
	BGCount  int     `json:"bg_count"`
	FGFreq   float64 `json:"fg_freq"`
	BGFreq   float64 `json:"bg_freq"` // smoothed background frequency
	Expected float64 `json:"expected"`
	Fold     float64 `json:"fold_enrichment"`
	Z        float64 `json:"z_score"`
}

// CountKmers counts canonical k-mers (a k-mer and its reverse complement
// are merged under the lexicographically smaller spelling). Windows
// containing N or any non-ACGT base are skipped. It returns the counts and
// the total number of counted windows.
func CountKmers(seqs []string, k int) (map[string]int, int, error) {
	if k < 1 {
		return nil, 0, fmt.Errorf("discovery: k must be >= 1, got %d", k)
	}
	counts := map[string]int{}
	total := 0
	for _, s := range seqs {
		for i := 0; i+k <= len(s); i++ {
			window := s[i : i+k]
			if !allACGT(window) {
				continue
			}
			canon, err := Canonical(window)
			if err != nil {
				return nil, 0, err
			}
			counts[canon]++
			total++
		}
	}
	return counts, total, nil
}

// Canonical returns the lexicographically smaller of a k-mer and its
// reverse complement.
func Canonical(kmer string) (string, error) {
	rc, err := iupac.ReverseComplement(kmer)
	if err != nil {
		return "", err
	}
	if rc < kmer {
		return rc, nil
	}
	return kmer, nil
}

func allACGT(s string) bool {
	for i := 0; i < len(s); i++ {
		switch s[i] {
		case 'A', 'C', 'G', 'T':
		default:
			return false
		}
	}
	return true
}

// Enrichment compares foreground and background k-mer counts. The
// background frequency uses add-0.5 smoothing over the distinct canonical
// k-mers observed in either set:
//
//	bgFreq  = (bgCount + 0.5) / (bgTotal + 0.5*K)
//	expected = fgTotal * bgFreq
//	fold     = fgFreq / bgFreq
//	z        = (fgCount - expected) / sqrt(expected)   (Poisson approx.)
//
// Results with FGCount < minCount are dropped. Output is sorted by z
// descending, then fold descending, then k-mer ascending.
func Enrichment(fgSeqs, bgSeqs []string, k, minCount int) ([]Result, error) {
	if minCount < 1 {
		return nil, fmt.Errorf("discovery: minCount must be >= 1, got %d", minCount)
	}
	fgCounts, fgTotal, err := CountKmers(fgSeqs, k)
	if err != nil {
		return nil, err
	}
	bgCounts, bgTotal, err := CountKmers(bgSeqs, k)
	if err != nil {
		return nil, err
	}
	if fgTotal == 0 {
		return nil, fmt.Errorf("discovery: foreground has no countable %d-mers", k)
	}
	if bgTotal == 0 {
		return nil, fmt.Errorf("discovery: background has no countable %d-mers", k)
	}
	distinct := map[string]bool{}
	for km := range fgCounts {
		distinct[km] = true
	}
	for km := range bgCounts {
		distinct[km] = true
	}
	K := float64(len(distinct))

	var results []Result
	for km, fg := range fgCounts {
		if fg < minCount {
			continue
		}
		bg := bgCounts[km]
		bgFreq := (float64(bg) + 0.5) / (float64(bgTotal) + 0.5*K)
		fgFreq := float64(fg) / float64(fgTotal)
		expected := float64(fgTotal) * bgFreq
		results = append(results, Result{
			Kmer:     km,
			FGCount:  fg,
			BGCount:  bg,
			FGFreq:   fgFreq,
			BGFreq:   bgFreq,
			Expected: expected,
			Fold:     fgFreq / bgFreq,
			Z:        (float64(fg) - expected) / math.Sqrt(expected),
		})
	}
	sort.Slice(results, func(i, j int) bool {
		if results[i].Z != results[j].Z {
			return results[i].Z > results[j].Z
		}
		if results[i].Fold != results[j].Fold {
			return results[i].Fold > results[j].Fold
		}
		return results[i].Kmer < results[j].Kmer
	})
	return results, nil
}
