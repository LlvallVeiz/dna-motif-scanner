package fasta

import "testing"

func TestParseMultiRecord(t *testing.T) {
	records, err := ParseString(">seq1 first record\nACGT\nACGT\n>seq2\nTTTT\n")
	if err != nil {
		t.Fatalf("ParseString: %v", err)
	}
	if len(records) != 2 {
		t.Fatalf("got %d records, want 2", len(records))
	}
	if records[0].ID != "seq1" || records[0].Description != "first record" {
		t.Errorf("record 0 header = %q / %q", records[0].ID, records[0].Description)
	}
	if records[0].Sequence != "ACGTACGT" {
		t.Errorf("record 0 sequence = %q, want ACGTACGT (multi-line joined)", records[0].Sequence)
	}
	if records[1].Sequence != "TTTT" {
		t.Errorf("record 1 sequence = %q", records[1].Sequence)
	}
}

func TestParseNormalisation(t *testing.T) {
	tests := []struct {
		name string
		in   string
		want string
	}{
		{"lowercase upper-cased", ">s\nacgt\n", "ACGT"},
		{"U converted to T", ">s\nACGU\n", "ACGT"},
		{"lowercase u converted", ">s\nacgu\n", "ACGT"},
		{"N kept", ">s\nACNT\n", "ACNT"},
		{"CRLF tolerated", ">s\r\nACGT\r\n", "ACGT"},
		{"blank lines ignored", ">s\n\nACGT\n\n", "ACGT"},
		{"surrounding spaces trimmed", ">s\n  ACGT  \n", "ACGT"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			records, err := ParseString(tt.in)
			if err != nil {
				t.Fatalf("ParseString: %v", err)
			}
			if records[0].Sequence != tt.want {
				t.Errorf("got %q, want %q", records[0].Sequence, tt.want)
			}
		})
	}
}

func TestParseErrors(t *testing.T) {
	tests := []struct {
		name string
		in   string
	}{
		{"empty input", ""},
		{"sequence before header", "ACGT\n>s\nACGT\n"},
		{"empty header", ">\nACGT\n"},
		{"record without sequence", ">s1\n>s2\nACGT\n"},
		{"last record without sequence", ">s1\nACGT\n>s2\n"},
		{"invalid base X", ">s\nACGX\n"},
		{"IUPAC code R rejected in sequence", ">s\nACGR\n"},
		{"digit rejected", ">s\nACG1\n"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := ParseString(tt.in); err == nil {
				t.Errorf("expected error, got nil")
			}
		})
	}
}

func TestBaseIndex(t *testing.T) {
	tests := []struct {
		base byte
		want int
	}{
		{'A', 0}, {'C', 1}, {'G', 2}, {'T', 3}, {'N', -1}, {'X', -1},
	}
	for _, tt := range tests {
		if got := BaseIndex(tt.base); got != tt.want {
			t.Errorf("BaseIndex(%c) = %d, want %d", tt.base, got, tt.want)
		}
	}
}

func TestNormalizeErrorPosition(t *testing.T) {
	if _, err := Normalize("ACXT"); err == nil {
		t.Fatal("expected error for X")
	}
	got, err := Normalize("acgun")
	if err != nil {
		t.Fatalf("Normalize: %v", err)
	}
	if got != "ACGTN" {
		t.Errorf("got %q, want ACGTN", got)
	}
}
