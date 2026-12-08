// Package report formats scan hits, enrichment results, and PWM summaries
// as TSV, JSON, or aligned text.
package report

import (
	"encoding/json"
	"fmt"
	"io"
	"strings"

	"dna-motif-scanner/internal/discovery"
	"dna-motif-scanner/internal/pwm"
	"dna-motif-scanner/internal/scan"
)

// HitsTSV writes hits as a tab-separated table with a header row.
func HitsTSV(w io.Writer, hits []scan.Hit) error {
	if _, err := fmt.Fprintln(w, "seq_id\tstart\tend\tstrand\tmatched\tscore\trel_score\tp_value"); err != nil {
		return err
	}
	for _, h := range hits {
		if _, err := fmt.Fprintf(w, "%s\t%d\t%d\t%s\t%s\t%.4f\t%.4f\t%.4g\n",
			h.SeqID, h.Start, h.End, h.Strand, h.Matched, h.Score, h.RelScore, h.PValue); err != nil {
			return err
		}
	}
	return nil
}

// HitsJSON writes hits as a JSON array (empty array, never null).
func HitsJSON(w io.Writer, hits []scan.Hit) error {
	if hits == nil {
		hits = []scan.Hit{}
	}
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(hits)
}

// HitsText writes hits as aligned, human-readable lines.
func HitsText(w io.Writer, hits []scan.Hit) error {
	if len(hits) == 0 {
		_, err := fmt.Fprintln(w, "no hits")
		return err
	}
	for _, h := range hits {
		if _, err := fmt.Fprintf(w, "%s:%d-%d (%s) %s score=%.4f rel=%.4f p=%.4g\n",
			h.SeqID, h.Start, h.End, h.Strand, h.Matched, h.Score, h.RelScore, h.PValue); err != nil {
			return err
		}
	}
	return nil
}

// WriteHits dispatches on format: "tsv", "json", or "text".
func WriteHits(w io.Writer, hits []scan.Hit, format string) error {
	switch format {
	case "tsv":
		return HitsTSV(w, hits)
	case "json":
		return HitsJSON(w, hits)
	case "text":
		return HitsText(w, hits)
	}
	return fmt.Errorf("report: unknown format %q (want tsv, json, or text)", format)
}

// EnrichmentTSV writes k-mer enrichment results as TSV.
func EnrichmentTSV(w io.Writer, results []discovery.Result) error {
	if _, err := fmt.Fprintln(w, "kmer\tfg_count\tbg_count\tfg_freq\tbg_freq\texpected\tfold\tz_score"); err != nil {
		return err
	}
	for _, r := range results {
		if _, err := fmt.Fprintf(w, "%s\t%d\t%d\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\n",
			r.Kmer, r.FGCount, r.BGCount, r.FGFreq, r.BGFreq, r.Expected, r.Fold, r.Z); err != nil {
			return err
		}
	}
	return nil
}

// EnrichmentJSON writes k-mer enrichment results as a JSON array.
func EnrichmentJSON(w io.Writer, results []discovery.Result) error {
	if results == nil {
		results = []discovery.Result{}
	}
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(results)
}

// WriteEnrichment dispatches on format: "tsv" or "json".
func WriteEnrichment(w io.Writer, results []discovery.Result, format string) error {
	switch format {
	case "tsv":
		return EnrichmentTSV(w, results)
	case "json":
		return EnrichmentJSON(w, results)
	}
	return fmt.Errorf("report: unknown format %q (want tsv or json)", format)
}

// PWMText renders a motif summary: consensus, information content, score
// range, and the probability and log-odds matrices.
func PWMText(w io.Writer, m *pwm.PWM) error {
	var b strings.Builder
	fmt.Fprintf(&b, "motif: %s\n", m.Name)
	fmt.Fprintf(&b, "width: %d\n", m.Width())
	fmt.Fprintf(&b, "consensus: %s\n", m.Consensus())
	fmt.Fprintf(&b, "background: A=%.4f C=%.4f G=%.4f T=%.4f\n",
		m.Background[0], m.Background[1], m.Background[2], m.Background[3])
	if m.Pseudocount > 0 {
		fmt.Fprintf(&b, "pseudocount: %g\n", m.Pseudocount)
	}
	fmt.Fprintf(&b, "total information content: %.4f bits\n", m.TotalInformationContent())
	fmt.Fprintf(&b, "max score: %.4f\n", m.MaxScore())
	fmt.Fprintf(&b, "min score: %.4f\n", m.MinScore())
	b.WriteString("\nposition probability matrix (rows = positions, columns = A C G T):\n")
	for i, col := range m.Prob {
		fmt.Fprintf(&b, "%2d  %.4f %.4f %.4f %.4f\n", i+1, col[0], col[1], col[2], col[3])
	}
	b.WriteString("\nlog-odds matrix (bits):\n")
	for i, col := range m.LogOdds {
		fmt.Fprintf(&b, "%2d  %+.4f %+.4f %+.4f %+.4f\n", i+1, col[0], col[1], col[2], col[3])
	}
	b.WriteString("\ninformation content per position (bits):\n")
	for i, v := range m.InformationContent() {
		fmt.Fprintf(&b, "%2d  %.4f\n", i+1, v)
	}
	_, err := io.WriteString(w, b.String())
	return err
}
