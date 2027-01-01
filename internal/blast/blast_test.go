package blast

import (
	"slices"
	"testing"
)

func TestBuildArgs(t *testing.T) {
	nuclArgs := func() (string, []string) {
		return buildArgs(Options{DBPath: "/db/seq", DBType: "nucl", MinID: 80, Threads: 2, EValue: "1E-20", MaxTarget: 10000}, "q.fa")
	}
	cmd, args := nuclArgs()
	if cmd != "blastn" {
		t.Errorf("expected blastn, got %s", cmd)
	}
	if slices.Contains(args, "-culling_limit") {
		t.Error("culling_limit must not be passed to BLAST")
	}
	if !slices.Contains(args, "-perc_identity") {
		t.Error("expected -perc_identity for nucleotide searches")
	}
	if idx := slices.Index(args, "-perc_identity"); idx >= 0 && args[idx+1] != "80" {
		t.Errorf("expected -perc_identity 80, got %s", args[idx+1])
	}

	cmd, args = buildArgs(Options{DBPath: "/db/seq", DBType: "prot", MinID: 80, Threads: 1, EValue: "1E-20", MaxTarget: 10000}, "")
	if cmd != "blastx" {
		t.Errorf("expected blastx, got %s", cmd)
	}
	if slices.Contains(args, "-perc_identity") {
		t.Error("blastx does not support -perc_identity")
	}
	if slices.Contains(args, "-culling_limit") {
		t.Error("culling_limit must not be passed to BLAST")
	}
}

func TestParseHitNormalisesStrand(t *testing.T) {
	fields := []string{
		"contig1", "500", "100", "1000",
		"db~~~gene~~~ACC~~~ABX", "10", "210", "300", "minus",
		"1e-30", "120", "200", "99.5", "0", "0", "desc", "MKL",
	}
	h := ParseHit(fields)
	if h.Strand != "-" || h.SStart != 210 || h.SEnd != 10 {
		t.Errorf("minus strand not normalised: %+v", h)
	}
	if h.QStart != 500 || h.QEnd != 100 {
		t.Errorf("query coords should be untouched for minus subject strand: %+v", h)
	}
	if h.BitScore != 120 || h.EValue != "1e-30" || h.QSeq != "MKL" {
		t.Errorf("unexpected parsed values: %+v", h)
	}

	// blastx reverse-strand hit: qstart > qend
	fields[8] = "plus"
	fields[1], fields[2] = "900", "300"
	h = ParseHit(fields)
	if h.Strand != "-" || h.QStart != 300 || h.QEnd != 900 {
		t.Errorf("blastx reverse hit not normalised: %+v", h)
	}
}
