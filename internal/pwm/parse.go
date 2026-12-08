package pwm

import (
	"bufio"
	"encoding/json"
	"fmt"
	"io"
	"strconv"
	"strings"
)

// motifJSON is the simple JSON motif format understood by this tool:
//
//	{"name": "TATA", "counts": [[A,C,G,T], ...]}   // PFM, built with pseudocount
//	{"name": "TATA", "pwm":    [[A,C,G,T], ...]}   // PPM, used as probabilities
//
// Each inner array is one column in A, C, G, T order. Exactly one of
// "counts" / "pwm" (alias "pfm" / "probabilities") must be present.
type motifJSON struct {
	Name          string      `json:"name"`
	Counts        [][]float64 `json:"counts"`
	PFM           [][]float64 `json:"pfm"`
	Probabilities [][]float64 `json:"pwm"`
	PPM           [][]float64 `json:"probabilities"`
}

// ParseMotifJSON parses the JSON motif format described above. Count
// matrices are built with the given pseudocount; probability matrices are
// normalised per column.
func ParseMotifJSON(data []byte, bg Background, pseudocount float64) (*PWM, error) {
	var mj motifJSON
	if err := json.Unmarshal(data, &mj); err != nil {
		return nil, fmt.Errorf("pwm: invalid motif JSON: %w", err)
	}
	counts := mj.Counts
	if counts == nil {
		counts = mj.PFM
	}
	probs := mj.Probabilities
	if probs == nil {
		probs = mj.PPM
	}
	if (counts == nil) == (probs == nil) {
		return nil, fmt.Errorf("pwm: motif JSON must contain exactly one of \"counts\" or \"pwm\"")
	}
	name := mj.Name
	if name == "" {
		name = "motif"
	}
	if counts != nil {
		return Build(name, counts, bg, pseudocount)
	}
	return FromProbabilities(name, probs, bg)
}

// ParseMEME parses the subset of the MEME motif format needed to read
// letter-probability matrices:
//
//	MOTIF <name> [<alt-name>]
//	letter-probability matrix: alength= 4 w= <width> nsites= <n> E= <e>
//	<width lines, each with 4 probabilities in A C G T order>
//
// Multiple MOTIF blocks are supported. Other MEME lines (headers, URL,
// background letter frequencies, ...) are ignored; the background is taken
// from bg, not from the file. Only alength=4 (DNA) is supported.
func ParseMEME(r io.Reader, bg Background) ([]*PWM, error) {
	var motifs []*PWM
	var name string
	var rows [][]float64
	wantRows := 0

	finish := func() error {
		if name == "" && wantRows == 0 {
			return nil
		}
		if len(rows) != wantRows {
			return fmt.Errorf("pwm: MEME motif %q: matrix has %d rows, want %d", name, len(rows), wantRows)
		}
		m, err := FromProbabilities(name, rows, bg)
		if err != nil {
			return fmt.Errorf("pwm: MEME motif %q: %w", name, err)
		}
		motifs = append(motifs, m)
		name, rows, wantRows = "", nil, 0
		return nil
	}

	scanner := bufio.NewScanner(r)
	scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	lineNo := 0
	for scanner.Scan() {
		lineNo++
		line := strings.TrimSpace(scanner.Text())
		if line == "" {
			continue
		}
		if wantRows > 0 && len(rows) < wantRows {
			fields := strings.Fields(line)
			if len(fields) != 4 {
				return nil, fmt.Errorf("pwm: MEME line %d: matrix row has %d fields, want 4", lineNo, len(fields))
			}
			row := make([]float64, 4)
			for i, f := range fields {
				v, err := strconv.ParseFloat(f, 64)
				if err != nil {
					return nil, fmt.Errorf("pwm: MEME line %d: %w", lineNo, err)
				}
				row[i] = v
			}
			rows = append(rows, row)
			if len(rows) == wantRows {
				if err := finish(); err != nil {
					return nil, err
				}
			}
			continue
		}
		switch {
		case strings.HasPrefix(line, "MOTIF "):
			if err := finish(); err != nil {
				return nil, err
			}
			fields := strings.Fields(line)
			if len(fields) < 2 {
				return nil, fmt.Errorf("pwm: MEME line %d: MOTIF without a name", lineNo)
			}
			name = fields[1]
		case strings.HasPrefix(line, "letter-probability matrix:"):
			if name == "" {
				return nil, fmt.Errorf("pwm: MEME line %d: matrix before any MOTIF line", lineNo)
			}
			w, err := memeMatrixWidth(line)
			if err != nil {
				return nil, fmt.Errorf("pwm: MEME line %d: %w", lineNo, err)
			}
			wantRows = w
			rows = nil
		default:
			// Ignore all other MEME bookkeeping lines.
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("pwm: %w", err)
	}
	if err := finish(); err != nil {
		return nil, err
	}
	if len(motifs) == 0 {
		return nil, fmt.Errorf("pwm: no MEME motifs found")
	}
	return motifs, nil
}

// memeMatrixWidth extracts w= from a letter-probability matrix header and
// checks alength= 4 when present.
func memeMatrixWidth(line string) (int, error) {
	width := 0
	fields := strings.Fields(strings.TrimPrefix(line, "letter-probability matrix:"))
	for i := 0; i < len(fields); i++ {
		key := strings.TrimSuffix(fields[i], "=")
		if fields[i] == key { // no '=' in this field; value may follow
			continue
		}
		value := ""
		if v := strings.TrimPrefix(fields[i], key+"="); v != "" {
			value = v
		} else if i+1 < len(fields) {
			value = fields[i+1]
			i++
		}
		switch key {
		case "alength":
			if value != "4" {
				return 0, fmt.Errorf("unsupported alength=%s (only DNA, alength=4)", value)
			}
		case "w":
			w, err := strconv.Atoi(value)
			if err != nil || w <= 0 {
				return 0, fmt.Errorf("invalid w=%q", value)
			}
			width = w
		}
	}
	if width == 0 {
		return 0, fmt.Errorf("letter-probability matrix header has no w=")
	}
	return width, nil
}
