// Package fasta parses and validates FASTA sequence records.
//
// Only the DNA alphabet A, C, G, T, N is accepted (U is normalised to T and
// lower-case input is upper-cased). IUPAC ambiguity codes other than N are
// rejected in sequence records: ambiguity belongs in patterns and motifs,
// not in the sequences being scanned.
package fasta

import (
	"bufio"
	"fmt"
	"io"
	"strings"
)

// Record is one FASTA entry.
type Record struct {
	ID          string
	Description string
	Sequence    string
}

// Parse reads all FASTA records from r. Sequence lines may span multiple
// lines; blank lines are ignored. It returns an error for sequence data
// before the first header, an empty header, a record with no sequence, or
// any character outside ACGTN/U.
func Parse(r io.Reader) ([]Record, error) {
	var records []Record
	var cur *Record
	var seq strings.Builder

	flush := func() error {
		if cur == nil {
			return nil
		}
		if seq.Len() == 0 {
			return fmt.Errorf("fasta: record %q has no sequence", cur.ID)
		}
		cur.Sequence = seq.String()
		records = append(records, *cur)
		seq.Reset()
		return nil
	}

	scanner := bufio.NewScanner(r)
	// Allow long sequence lines (up to 10 MiB) instead of the 64 KiB default.
	scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	lineNo := 0
	for scanner.Scan() {
		lineNo++
		line := strings.TrimRight(scanner.Text(), "\r")
		trimmed := strings.TrimSpace(line)
		if trimmed == "" {
			continue
		}
		if strings.HasPrefix(trimmed, ">") {
			if err := flush(); err != nil {
				return nil, err
			}
			header := strings.TrimSpace(trimmed[1:])
			if header == "" {
				return nil, fmt.Errorf("fasta: line %d: empty header", lineNo)
			}
			id := header
			desc := ""
			if i := strings.IndexAny(header, " \t"); i >= 0 {
				id = header[:i]
				desc = strings.TrimSpace(header[i+1:])
			}
			cur = &Record{ID: id, Description: desc}
			continue
		}
		if cur == nil {
			return nil, fmt.Errorf("fasta: line %d: sequence data before first header", lineNo)
		}
		normalised, err := Normalize(trimmed)
		if err != nil {
			return nil, fmt.Errorf("fasta: line %d (record %q): %w", lineNo, cur.ID, err)
		}
		seq.WriteString(normalised)
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("fasta: %w", err)
	}
	if err := flush(); err != nil {
		return nil, err
	}
	if len(records) == 0 {
		return nil, fmt.Errorf("fasta: no records found")
	}
	return records, nil
}

// ParseString is Parse over an in-memory string.
func ParseString(s string) ([]Record, error) {
	return Parse(strings.NewReader(s))
}

// Normalize upper-cases a sequence, converts U to T, and validates that
// every character is one of A, C, G, T, N (after conversion).
func Normalize(seq string) (string, error) {
	var b strings.Builder
	b.Grow(len(seq))
	for i := 0; i < len(seq); i++ {
		c := seq[i]
		if c >= 'a' && c <= 'z' {
			c -= 'a' - 'A'
		}
		if c == 'U' {
			c = 'T'
		}
		switch c {
		case 'A', 'C', 'G', 'T', 'N':
			b.WriteByte(c)
		default:
			return "", fmt.Errorf("invalid base %q at position %d (allowed: A C G T N U)", rune(seq[i]), i+1)
		}
	}
	return b.String(), nil
}

// BaseIndex maps a base to its column index in A, C, G, T order.
// It returns -1 for N and for any other character.
func BaseIndex(c byte) int {
	switch c {
	case 'A':
		return 0
	case 'C':
		return 1
	case 'G':
		return 2
	case 'T':
		return 3
	}
	return -1
}

// Sequences returns just the sequences of records, in order.
func Sequences(records []Record) []string {
	out := make([]string, len(records))
	for i, r := range records {
		out[i] = r.Sequence
	}
	return out
}
