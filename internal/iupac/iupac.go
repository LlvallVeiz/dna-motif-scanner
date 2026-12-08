// Package iupac implements the IUPAC nucleotide ambiguity codes
// (Cornish-Bowden, 1985) for pattern matching against DNA sequences.
//
// A pattern is a string of IUPAC codes. A sequence base matches a code if
// the base is a member of the code's set. The ambiguous sequence base N
// matches only the pattern code N: an unknown base cannot confirm a
// specific code.
package iupac

import (
	"fmt"
	"strings"
)

// sets maps each IUPAC code to the set of bases it stands for, in ACGT order.
var sets = map[byte]string{
	'A': "A",
	'C': "C",
	'G': "G",
	'T': "T",
	'U': "T",
	'R': "AG",  // purine
	'Y': "CT",  // pyrimidine
	'S': "CG",  // strong
	'W': "AT",  // weak
	'K': "GT",  // keto
	'M': "AC",  // amino
	'B': "CGT", // not A
	'D': "AGT", // not C
	'H': "ACT", // not G
	'V': "ACG", // not T
	'N': "ACGT",
}

// complements maps each IUPAC code to its complement code.
var complements = map[byte]byte{
	'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'U': 'A',
	'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W', 'K': 'M', 'M': 'K',
	'B': 'V', 'V': 'B', 'D': 'H', 'H': 'D', 'N': 'N',
}

// Set returns the bases an IUPAC code stands for, e.g. Set('R') = "AG".
func Set(code byte) (string, bool) {
	s, ok := sets[code]
	return s, ok
}

// NormalizePattern upper-cases a pattern, converts U to T, and validates
// that every character is a known IUPAC code.
func NormalizePattern(pattern string) (string, error) {
	pattern = strings.ToUpper(strings.TrimSpace(pattern))
	if pattern == "" {
		return "", fmt.Errorf("iupac: empty pattern")
	}
	for i := 0; i < len(pattern); i++ {
		if _, ok := sets[pattern[i]]; !ok {
			return "", fmt.Errorf("iupac: invalid code %q at position %d", rune(pattern[i]), i+1)
		}
	}
	return strings.ReplaceAll(pattern, "U", "T"), nil
}

// MatchesBase reports whether sequence base (A, C, G, T, or N) matches an
// IUPAC code. Sequence N matches only code N.
func MatchesBase(code, base byte) bool {
	if base == 'N' {
		return code == 'N'
	}
	set, ok := sets[code]
	if !ok {
		return false
	}
	return strings.IndexByte(set, base) >= 0
}

// CountMismatches counts positions where seq does not match pattern.
// Both must have the same length and pattern must be normalised.
func CountMismatches(pattern, seq string) (int, error) {
	if len(pattern) != len(seq) {
		return 0, fmt.Errorf("iupac: pattern length %d != sequence length %d", len(pattern), len(seq))
	}
	mismatches := 0
	for i := 0; i < len(pattern); i++ {
		if _, ok := sets[pattern[i]]; !ok {
			return 0, fmt.Errorf("iupac: invalid code %q at position %d", rune(pattern[i]), i+1)
		}
		switch seq[i] {
		case 'A', 'C', 'G', 'T', 'N':
		default:
			return 0, fmt.Errorf("iupac: invalid sequence base %q at position %d", rune(seq[i]), i+1)
		}
		if !MatchesBase(pattern[i], seq[i]) {
			mismatches++
		}
	}
	return mismatches, nil
}

// Match reports whether seq matches pattern with at most maxMismatches
// mismatching positions, and returns the actual mismatch count.
func Match(pattern, seq string, maxMismatches int) (bool, int, error) {
	if maxMismatches < 0 {
		return false, 0, fmt.Errorf("iupac: maxMismatches must be >= 0")
	}
	mismatches, err := CountMismatches(pattern, seq)
	if err != nil {
		return false, 0, err
	}
	return mismatches <= maxMismatches, mismatches, nil
}

// Complement returns the complement of a single IUPAC code or base.
func Complement(code byte) (byte, error) {
	c, ok := complements[code]
	if !ok {
		return 0, fmt.Errorf("iupac: no complement for %q", rune(code))
	}
	return c, nil
}

// ReverseComplement returns the reverse complement of an IUPAC pattern or
// of a plain ACGTN sequence (N complements to N).
func ReverseComplement(s string) (string, error) {
	out := make([]byte, len(s))
	for i := 0; i < len(s); i++ {
		c, err := Complement(s[i])
		if err != nil {
			return "", fmt.Errorf("iupac: position %d: %w", i+1, err)
		}
		out[len(s)-1-i] = c
	}
	return string(out), nil
}

// MatchProbability returns the probability that a random sequence drawn
// iid from a uniform ACGT background matches pattern at one position:
// |set| / 4.
func MatchProbability(code byte) (float64, error) {
	set, ok := sets[code]
	if !ok {
		return 0, fmt.Errorf("iupac: invalid code %q", rune(code))
	}
	return float64(len(set)) / 4.0, nil
}

// PValueAtMostMismatches returns P(mismatches <= k) for a random iid
// uniform-background sequence of the pattern's length, computed exactly by
// a small dynamic program over positions. It is the p-value of an observed
// match with k mismatches.
func PValueAtMostMismatches(pattern string, k int) (float64, error) {
	pattern, err := NormalizePattern(pattern)
	if err != nil {
		return 0, err
	}
	if k < 0 {
		return 0, fmt.Errorf("iupac: k must be >= 0")
	}
	// dp[m] = probability of exactly m mismatches so far.
	dp := []float64{1.0}
	for i := 0; i < len(pattern); i++ {
		pMatch, err := MatchProbability(pattern[i])
		if err != nil {
			return 0, err
		}
		next := make([]float64, len(dp)+1)
		for m, p := range dp {
			next[m] += p * pMatch
			next[m+1] += p * (1 - pMatch)
		}
		dp = next
	}
	if k >= len(dp) {
		return 1.0, nil
	}
	sum := 0.0
	for m := 0; m <= k; m++ {
		sum += dp[m]
	}
	return sum, nil
}
