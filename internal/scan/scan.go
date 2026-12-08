// Package scan finds motif occurrences in sequences.
//
// Coordinates are 1-based on the forward strand with Start <= End. For a
// hit on the minus strand, Matched is reported in motif orientation (the
// reverse complement of the forward-strand window), which is the string
// the motif "saw".
package scan

import (
	"fmt"
	"sort"

	"dna-motif-scanner/internal/fasta"
	"dna-motif-scanner/internal/iupac"
	"dna-motif-scanner/internal/pwm"
	"dna-motif-scanner/internal/stats"
)

// Hit is one motif occurrence.
type Hit struct {
	SeqID    string  `json:"seq_id"`
	Start    int     `json:"start"` // 1-based, forward strand
	End      int     `json:"end"`   // 1-based inclusive
	Strand   string  `json:"strand"`
	Matched  string  `json:"matched"`
	Score    float64 `json:"score"`
	RelScore float64 `json:"rel_score"`
	PValue   float64 `json:"p_value"`
}

// Options controls PWM scanning. A threshold is applied only when its Has*
// flag is set; with no thresholds every window is reported.
type Options struct {
	MinScore    float64
	HasMinScore bool
	MinRelScore float64 // in [0, 1]
	HasMinRel   bool
	MaxPValue   float64 // in (0, 1]
	HasMaxP     bool
	Strands     string // "+", "-", or "" / "+-" for both
	NonOverlap  bool   // greedily keep the best-scoring non-overlapping hits per sequence
}

func (o Options) strands() (plus, minus bool, err error) {
	switch o.Strands {
	case "", "+-", "both":
		return true, true, nil
	case "+":
		return true, false, nil
	case "-":
		return false, true, nil
	}
	return false, false, fmt.Errorf("scan: invalid strands %q (want +, -, or both)", o.Strands)
}

func (o Options) validate() error {
	if _, _, err := o.strands(); err != nil {
		return err
	}
	if o.HasMinRel && (o.MinRelScore < 0 || o.MinRelScore > 1) {
		return fmt.Errorf("scan: min relative score %v outside [0, 1]", o.MinRelScore)
	}
	if o.HasMaxP && (o.MaxPValue <= 0 || o.MaxPValue > 1) {
		return fmt.Errorf("scan: max p-value %v outside (0, 1]", o.MaxPValue)
	}
	return nil
}

// ScanPWM scans records with a PWM on the requested strands. Hits are
// ordered by input record, then start, then strand (+ before -), unless
// NonOverlap reorders internally (output order is the same).
func ScanPWM(records []fasta.Record, m *pwm.PWM, opts Options) ([]Hit, error) {
	if err := opts.validate(); err != nil {
		return nil, err
	}
	plus, minus, _ := opts.strands()
	dist, err := stats.BuildDistribution(m, stats.DefaultScale)
	if err != nil {
		return nil, err
	}
	rc := m.ReverseComplement()
	w := m.Width()

	var hits []Hit
	for _, rec := range records {
		seq := rec.Sequence
		if len(seq) < w {
			continue
		}
		for start := 0; start+w <= len(seq); start++ {
			window := seq[start : start+w]
			if plus {
				score, err := m.Score(window)
				if err != nil {
					return nil, err
				}
				if h, ok := makeHit(rec.ID, start, w, "+", window, score, m, dist, opts); ok {
					hits = append(hits, h)
				}
			}
			if minus {
				rev, err := iupac.ReverseComplement(window)
				if err != nil {
					return nil, err
				}
				score, err := rc.Score(window)
				if err != nil {
					return nil, err
				}
				// rc.Score(window) == m.Score(rev); report rev as matched.
				if h, ok := makeHit(rec.ID, start, w, "-", rev, score, m, dist, opts); ok {
					hits = append(hits, h)
				}
			}
		}
	}
	if opts.NonOverlap {
		hits = nonOverlap(hits)
	}
	sortHits(hits, records)
	return hits, nil
}

func makeHit(seqID string, start0, w int, strand, matched string, score float64, m *pwm.PWM, dist *stats.Distribution, opts Options) (Hit, bool) {
	rel := m.RelativeScore(score)
	p := dist.PValue(score)
	if opts.HasMinScore && score < opts.MinScore {
		return Hit{}, false
	}
	if opts.HasMinRel && rel < opts.MinRelScore {
		return Hit{}, false
	}
	if opts.HasMaxP && p > opts.MaxPValue {
		return Hit{}, false
	}
	return Hit{
		SeqID:    seqID,
		Start:    start0 + 1,
		End:      start0 + w,
		Strand:   strand,
		Matched:  matched,
		Score:    score,
		RelScore: rel,
		PValue:   p,
	}, true
}

// nonOverlap keeps, per sequence, a greedy best-first set of hits whose
// [Start, End] intervals do not overlap (either strand).
func nonOverlap(hits []Hit) []Hit {
	bySeq := map[string][]Hit{}
	var order []string
	for _, h := range hits {
		if _, seen := bySeq[h.SeqID]; !seen {
			order = append(order, h.SeqID)
		}
		bySeq[h.SeqID] = append(bySeq[h.SeqID], h)
	}
	var kept []Hit
	for _, id := range order {
		hs := bySeq[id]
		sort.SliceStable(hs, func(i, j int) bool { return hs[i].Score > hs[j].Score })
		var chosen []Hit
		for _, h := range hs {
			overlap := false
			for _, c := range chosen {
				if h.Start <= c.End && c.Start <= h.End {
					overlap = true
					break
				}
			}
			if !overlap {
				chosen = append(chosen, h)
			}
		}
		kept = append(kept, chosen...)
	}
	return kept
}

func sortHits(hits []Hit, records []fasta.Record) {
	order := map[string]int{}
	for i, r := range records {
		order[r.ID] = i
	}
	sort.SliceStable(hits, func(i, j int) bool {
		a, b := hits[i], hits[j]
		if order[a.SeqID] != order[b.SeqID] {
			return order[a.SeqID] < order[b.SeqID]
		}
		if a.Start != b.Start {
			return a.Start < b.Start
		}
		return a.Strand < b.Strand // "+" (0x2B) before "-" (0x2D)
	})
}

// ScanIUPAC scans records with an IUPAC pattern allowing up to
// maxMismatches mismatches. Score is the number of matching positions,
// RelScore the matching fraction, and PValue the exact probability of at
// most that many mismatches under a uniform iid background.
func ScanIUPAC(records []fasta.Record, pattern string, maxMismatches int, strands string) ([]Hit, error) {
	pattern, err := iupac.NormalizePattern(pattern)
	if err != nil {
		return nil, err
	}
	if maxMismatches < 0 {
		return nil, fmt.Errorf("scan: maxMismatches must be >= 0")
	}
	plus, minus, err := Options{Strands: strands}.strands()
	if err != nil {
		return nil, err
	}
	rcPattern, err := iupac.ReverseComplement(pattern)
	if err != nil {
		return nil, err
	}
	w := len(pattern)

	var hits []Hit
	for _, rec := range records {
		seq := rec.Sequence
		if len(seq) < w {
			continue
		}
		for start := 0; start+w <= len(seq); start++ {
			window := seq[start : start+w]
			if plus {
				ok, mism, err := iupac.Match(pattern, window, maxMismatches)
				if err != nil {
					return nil, err
				}
				if ok {
					h, err := iupacHit(rec.ID, start, w, "+", window, pattern, mism)
					if err != nil {
						return nil, err
					}
					hits = append(hits, h)
				}
			}
			if minus {
				ok, mism, err := iupac.Match(rcPattern, window, maxMismatches)
				if err != nil {
					return nil, err
				}
				if ok {
					rev, err := iupac.ReverseComplement(window)
					if err != nil {
						return nil, err
					}
					h, err := iupacHit(rec.ID, start, w, "-", rev, pattern, mism)
					if err != nil {
						return nil, err
					}
					hits = append(hits, h)
				}
			}
		}
	}
	sortHits(hits, records)
	return hits, nil
}

func iupacHit(seqID string, start0, w int, strand, matched, pattern string, mismatches int) (Hit, error) {
	p, err := iupac.PValueAtMostMismatches(pattern, mismatches)
	if err != nil {
		return Hit{}, err
	}
	matches := w - mismatches
	return Hit{
		SeqID:    seqID,
		Start:    start0 + 1,
		End:      start0 + w,
		Strand:   strand,
		Matched:  matched,
		Score:    float64(matches),
		RelScore: float64(matches) / float64(w),
		PValue:   p,
	}, nil
}
