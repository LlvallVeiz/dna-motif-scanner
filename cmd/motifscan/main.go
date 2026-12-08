// Command motifscan scans DNA sequences for transcription-factor-style
// motifs represented as IUPAC patterns or position weight matrices.
//
// Usage:
//
//	motifscan scan     --motif MOTIF.json|MOTIF.meme --fasta SEQ.fa [options]
//	motifscan iupac    --pattern CANNTG --fasta SEQ.fa [options]
//	motifscan build    --pfm PFM.json [options]
//	motifscan info     --motif MOTIF.json|MOTIF.meme [options]
//	motifscan discover --fg FG.fa --bg BG.fa [options]
package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"dna-motif-scanner/internal/discovery"
	"dna-motif-scanner/internal/fasta"
	"dna-motif-scanner/internal/pwm"
	"dna-motif-scanner/internal/report"
	"dna-motif-scanner/internal/scan"
)

func main() {
	if err := run(os.Args[1:]); err != nil {
		fmt.Fprintln(os.Stderr, "motifscan:", err)
		os.Exit(1)
	}
}

func run(args []string) error {
	if len(args) == 0 {
		usage()
		return fmt.Errorf("no subcommand given")
	}
	switch args[0] {
	case "scan":
		return cmdScan(args[1:])
	case "iupac":
		return cmdIUPAC(args[1:])
	case "build":
		return cmdBuild(args[1:])
	case "info":
		return cmdInfo(args[1:])
	case "discover":
		return cmdDiscover(args[1:])
	case "help", "-h", "--help":
		usage()
		return nil
	}
	usage()
	return fmt.Errorf("unknown subcommand %q", args[0])
}

func usage() {
	fmt.Fprint(os.Stderr, `motifscan - scan DNA sequences for IUPAC patterns and PWM motifs

usage:
  motifscan scan     --motif MOTIF.json|MOTIF.meme --fasta SEQ.fa [options]
  motifscan iupac    --pattern CANNTG --fasta SEQ.fa [options]
  motifscan build    --pfm PFM.json [options]
  motifscan info     --motif MOTIF.json|MOTIF.meme [options]
  motifscan discover --fg FG.fa --bg BG.fa [options]

run "motifscan <subcommand> -h" for subcommand options
`)
}

// loadMotif reads a motif file, detecting JSON vs MEME by content.
func loadMotif(path string, bg pwm.Background, pseudocount float64) (*pwm.PWM, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if strings.HasPrefix(strings.TrimSpace(string(data)), "{") {
		return pwm.ParseMotifJSON(data, bg, pseudocount)
	}
	motifs, err := pwm.ParseMEME(strings.NewReader(string(data)), bg)
	if err != nil {
		return nil, err
	}
	if len(motifs) > 1 {
		fmt.Fprintf(os.Stderr, "motifscan: %s contains %d motifs; using the first (%s)\n", path, len(motifs), motifs[0].Name)
	}
	return motifs[0], nil
}

func loadFASTA(path string) ([]fasta.Record, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	return fasta.Parse(f)
}

// backgroundFor resolves --bg uniform|sequence. Sequence backgrounds are
// estimated from the records being scanned.
func backgroundFor(mode string, records []fasta.Record) (pwm.Background, error) {
	switch mode {
	case "uniform":
		return pwm.UniformBackground(), nil
	case "sequence":
		if records == nil {
			return pwm.Background{}, fmt.Errorf("--bg sequence needs sequences to estimate from")
		}
		return pwm.BackgroundFromSequences(fasta.Sequences(records))
	}
	return pwm.Background{}, fmt.Errorf("invalid --bg %q (want uniform or sequence)", mode)
}

func cmdScan(args []string) error {
	fs := flag.NewFlagSet("scan", flag.ContinueOnError)
	motifPath := fs.String("motif", "", "motif file: JSON (counts or pwm) or MEME letter-probability matrix")
	fastaPath := fs.String("fasta", "", "FASTA file to scan")
	format := fs.String("format", "tsv", "output format: tsv, json, or text")
	minRel := fs.Float64("min-rel", 0.8, "minimum relative score in [0,1] (-1 disables)")
	minScore := fs.Float64("min-score", 0, "minimum absolute log-odds score (only with --use-min-score)")
	useMinScore := fs.Bool("use-min-score", false, "apply --min-score")
	maxP := fs.Float64("max-pvalue", 0, "maximum p-value in (0,1] (0 disables)")
	strands := fs.String("strand", "both", "strands to scan: +, -, or both")
	nonOverlap := fs.Bool("non-overlap", false, "keep only the best non-overlapping hits per sequence")
	pseudocount := fs.Float64("pseudocount", 0.5, "pseudocount for count-based motifs")
	bgMode := fs.String("bg", "uniform", "background model: uniform or sequence")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *motifPath == "" || *fastaPath == "" {
		return fmt.Errorf("scan: --motif and --fasta are required")
	}
	records, err := loadFASTA(*fastaPath)
	if err != nil {
		return err
	}
	bg, err := backgroundFor(*bgMode, records)
	if err != nil {
		return err
	}
	m, err := loadMotif(*motifPath, bg, *pseudocount)
	if err != nil {
		return err
	}
	opts := scan.Options{Strands: *strands, NonOverlap: *nonOverlap}
	if *minRel >= 0 {
		opts.MinRelScore, opts.HasMinRel = *minRel, true
	}
	if *useMinScore {
		opts.MinScore, opts.HasMinScore = *minScore, true
	}
	if *maxP > 0 {
		opts.MaxPValue, opts.HasMaxP = *maxP, true
	}
	hits, err := scan.ScanPWM(records, m, opts)
	if err != nil {
		return err
	}
	return report.WriteHits(os.Stdout, hits, *format)
}

func cmdIUPAC(args []string) error {
	fs := flag.NewFlagSet("iupac", flag.ContinueOnError)
	pattern := fs.String("pattern", "", "IUPAC pattern, e.g. CANNTG")
	fastaPath := fs.String("fasta", "", "FASTA file to scan")
	format := fs.String("format", "tsv", "output format: tsv, json, or text")
	mismatches := fs.Int("mismatches", 0, "maximum mismatches allowed")
	strands := fs.String("strand", "both", "strands to scan: +, -, or both")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *pattern == "" || *fastaPath == "" {
		return fmt.Errorf("iupac: --pattern and --fasta are required")
	}
	records, err := loadFASTA(*fastaPath)
	if err != nil {
		return err
	}
	hits, err := scan.ScanIUPAC(records, *pattern, *mismatches, *strands)
	if err != nil {
		return err
	}
	return report.WriteHits(os.Stdout, hits, *format)
}

func cmdBuild(args []string) error {
	fs := flag.NewFlagSet("build", flag.ContinueOnError)
	pfmPath := fs.String("pfm", "", "PFM JSON file: {\"name\": ..., \"counts\": [[A,C,G,T], ...]}")
	pseudocount := fs.Float64("pseudocount", 0.5, "pseudocount added to every count")
	bgMode := fs.String("bg", "uniform", "background model: uniform or sequence (sequence needs --fasta)")
	fastaPath := fs.String("fasta", "", "FASTA file for --bg sequence")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *pfmPath == "" {
		return fmt.Errorf("build: --pfm is required")
	}
	var records []fasta.Record
	if *fastaPath != "" {
		var err error
		records, err = loadFASTA(*fastaPath)
		if err != nil {
			return err
		}
	}
	bg, err := backgroundFor(*bgMode, records)
	if err != nil {
		return err
	}
	m, err := loadMotif(*pfmPath, bg, *pseudocount)
	if err != nil {
		return err
	}
	return report.PWMText(os.Stdout, m)
}

func cmdInfo(args []string) error {
	fs := flag.NewFlagSet("info", flag.ContinueOnError)
	motifPath := fs.String("motif", "", "motif file: JSON or MEME")
	pseudocount := fs.Float64("pseudocount", 0.5, "pseudocount for count-based motifs")
	bgMode := fs.String("bg", "uniform", "background model: uniform or sequence (sequence needs --fasta)")
	fastaPath := fs.String("fasta", "", "FASTA file for --bg sequence")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *motifPath == "" {
		return fmt.Errorf("info: --motif is required")
	}
	var records []fasta.Record
	if *fastaPath != "" {
		var err error
		records, err = loadFASTA(*fastaPath)
		if err != nil {
			return err
		}
	}
	bg, err := backgroundFor(*bgMode, records)
	if err != nil {
		return err
	}
	m, err := loadMotif(*motifPath, bg, *pseudocount)
	if err != nil {
		return err
	}
	return report.PWMText(os.Stdout, m)
}

func cmdDiscover(args []string) error {
	fs := flag.NewFlagSet("discover", flag.ContinueOnError)
	fgPath := fs.String("fg", "", "foreground FASTA")
	bgPath := fs.String("bg", "", "background FASTA")
	k := fs.Int("k", 6, "k-mer length")
	minCount := fs.Int("min-count", 2, "minimum foreground count")
	top := fs.Int("top", 20, "maximum rows to print (0 = all)")
	format := fs.String("format", "tsv", "output format: tsv or json")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *fgPath == "" || *bgPath == "" {
		return fmt.Errorf("discover: --fg and --bg are required")
	}
	fg, err := loadFASTA(*fgPath)
	if err != nil {
		return err
	}
	bgRecs, err := loadFASTA(*bgPath)
	if err != nil {
		return err
	}
	results, err := discovery.Enrichment(fasta.Sequences(fg), fasta.Sequences(bgRecs), *k, *minCount)
	if err != nil {
		return err
	}
	if *top > 0 && len(results) > *top {
		results = results[:*top]
	}
	fmt.Fprintln(os.Stderr, "note: k-mer enrichment is exploratory; z-scores are uncorrected for multiple testing")
	return report.WriteEnrichment(os.Stdout, results, *format)
}
