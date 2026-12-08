package iupac

import (
	"math"
	"testing"
)

func TestMatchesBaseTable(t *testing.T) {
	tests := []struct {
		code, base byte
		want       bool
	}{
		{'A', 'A', true}, {'A', 'C', false},
		{'R', 'A', true}, {'R', 'G', true}, {'R', 'C', false}, {'R', 'T', false},
		{'Y', 'C', true}, {'Y', 'T', true}, {'Y', 'A', false},
		{'S', 'G', true}, {'S', 'C', true}, {'S', 'A', false},
		{'W', 'A', true}, {'W', 'T', true}, {'W', 'G', false},
		{'K', 'G', true}, {'K', 'T', true}, {'K', 'A', false},
		{'M', 'A', true}, {'M', 'C', true}, {'M', 'T', false},
		{'B', 'C', true}, {'B', 'A', false},
		{'D', 'A', true}, {'D', 'C', false},
		{'H', 'T', true}, {'H', 'G', false},
		{'V', 'G', true}, {'V', 'T', false},
		{'N', 'A', true}, {'N', 'C', true}, {'N', 'G', true}, {'N', 'T', true},
		// Sequence N only matches code N.
		{'A', 'N', false}, {'N', 'N', true}, {'R', 'N', false},
	}
	for _, tt := range tests {
		if got := MatchesBase(tt.code, tt.base); got != tt.want {
			t.Errorf("MatchesBase(%c, %c) = %v, want %v", tt.code, tt.base, got, tt.want)
		}
	}
}

func TestTATAWA(t *testing.T) {
	// W = A or T at position 5. TATAWA matches TATAAA (W=A) and TATATA
	// (W=T), but not TATACA (C is not in W). TATAAT differs at the last
	// position (T vs A), so it is exactly one mismatch away.
	tests := []struct {
		seq  string
		want bool
	}{
		{"TATAAA", true},
		{"TATATA", true},
		{"TATACA", false},
		{"TATAAT", false},
		{"CATAAA", false},
	}
	for _, tt := range tests {
		ok, _, err := Match("TATAWA", tt.seq, 0)
		if err != nil {
			t.Fatalf("Match: %v", err)
		}
		if ok != tt.want {
			t.Errorf("Match(TATAWA, %s) = %v, want %v", tt.seq, ok, tt.want)
		}
	}
	if _, _, err := Match("TATAWA", "TATAWA", 0); err == nil {
		t.Error("expected error for W in sequence")
	}
	ok, mism, err := Match("TATAWA", "CATAAA", 0)
	if err != nil || ok || mism != 1 {
		t.Errorf("CATAAA: ok=%v mism=%d err=%v, want false/1/nil", ok, mism, err)
	}
}

func TestMismatchAllowance(t *testing.T) {
	// TATACA vs TATAWA: position 5 C vs W -> exactly 1 mismatch.
	ok, mism, err := Match("TATAWA", "TATACA", 1)
	if err != nil || !ok || mism != 1 {
		t.Errorf("allow 1: ok=%v mism=%d err=%v, want true/1/nil", ok, mism, err)
	}
	ok, _, _ = Match("TATAWA", "TATACA", 0)
	if ok {
		t.Error("allow 0 should not match")
	}
	if _, _, err := Match("TATAWA", "TATACA", -1); err == nil {
		t.Error("expected error for negative allowance")
	}
	if _, _, err := Match("TATAWA", "TATA", 0); err == nil {
		t.Error("expected error for length mismatch")
	}
}

func TestReverseComplement(t *testing.T) {
	tests := []struct{ in, want string }{
		{"TATAAA", "TTTATA"},
		{"CANNTG", "CANNTG"}, // E-box pattern is a revcomp palindrome
		{"ACGTRY", "RYACGT"},
		{"BDHV", "BDHV"},
		{"ACGTN", "NACGT"},
		{"TATAWA", "TWTATA"},
	}
	for _, tt := range tests {
		got, err := ReverseComplement(tt.in)
		if err != nil {
			t.Fatalf("ReverseComplement(%s): %v", tt.in, err)
		}
		if got != tt.want {
			t.Errorf("ReverseComplement(%s) = %s, want %s", tt.in, got, tt.want)
		}
	}
	if _, err := ReverseComplement("ACGX"); err == nil {
		t.Error("expected error for X")
	}
}

func TestNormalizePattern(t *testing.T) {
	got, err := NormalizePattern(" cannug ")
	if err != nil {
		t.Fatalf("NormalizePattern: %v", err)
	}
	if got != "CANNTG" {
		t.Errorf("got %q, want CANNTG", got)
	}
	for _, bad := range []string{"", "CANX", "CA1"} {
		if _, err := NormalizePattern(bad); err == nil {
			t.Errorf("NormalizePattern(%q): expected error", bad)
		}
	}
}

func TestPValueAtMostMismatches(t *testing.T) {
	// TATAWA, 0 mismatches: (1/4)^5 * (2/4) = 2/4096 = 0.00048828125.
	p, err := PValueAtMostMismatches("TATAWA", 0)
	if err != nil {
		t.Fatalf("PValue: %v", err)
	}
	if math.Abs(p-0.00048828125) > 1e-12 {
		t.Errorf("p = %v, want 0.00048828125", p)
	}
	// CANNTG, 0 mismatches: (1/4)^4 = 1/256.
	p, _ = PValueAtMostMismatches("CANNTG", 0)
	if math.Abs(p-1.0/256.0) > 1e-12 {
		t.Errorf("p = %v, want %v", p, 1.0/256.0)
	}
	// All mismatches allowed -> p = 1.
	p, _ = PValueAtMostMismatches("TATAWA", 6)
	if p != 1 {
		t.Errorf("p = %v, want 1", p)
	}
	// Monotonic in k.
	p0, _ := PValueAtMostMismatches("TATAWA", 0)
	p1, _ := PValueAtMostMismatches("TATAWA", 1)
	p2, _ := PValueAtMostMismatches("TATAWA", 2)
	if !(p0 < p1 && p1 < p2) {
		t.Errorf("not monotonic: %v %v %v", p0, p1, p2)
	}
	// Hand check for k=1: p0 + sum over positions of P(only that position
	// mismatches). Positions with match prob 1/4 (five of them) contribute
	// (3/4)*(1/4)^4*(2/4); the W position contributes (2/4)*(1/4)^5.
	want := 0.00048828125 + 5*(0.75*math.Pow(0.25, 4)*0.5) + 0.5*math.Pow(0.25, 5)
	if math.Abs(p1-want) > 1e-12 {
		t.Errorf("p1 = %v, want %v", p1, want)
	}
}
