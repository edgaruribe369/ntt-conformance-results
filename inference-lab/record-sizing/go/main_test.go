// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
package main

import (
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"os"
	"slices"
	"testing"
)

// Simplified startup schedule. Saturation at the maximum record size occurs
// before the byte threshold in these runs. We independently check that fact
// against every recorded length sequence.
func schedule(size, writes int, disabled bool) []int {
	seq := make([]int, 0, writes+9)
	for range writes {
		for remaining := size; remaining > 0; {
			limit := 16384
			if !disabled {
				limit = min(limit, 1186*(len(seq)+1))
			}
			n := min(limit, remaining)
			seq = append(seq, n+22)
			remaining -= n
		}
	}
	return seq
}

func TestExtraRecords(t *testing.T) {
	ends := []int{1186, 3558, 4744, 7116, 8302, 10674, 11860, 14232, 15418, 16384}
	previous := 0
	for want, end := range ends {
		for s := previous + 1; s <= end; s++ {
			// Once 14 records have been emitted, every subsequent single
			// write of at most 16 KiB occupies exactly one record.
			v := schedule(s, 14, false)
			if len(v)-14 != want {
				t.Fatalf("unit %d has %d extra records, expected %d", s, len(v)-14, want)
			}
			w := schedule(s, 15, false)
			if len(w) != len(v)+1 || w[len(w)-1] != s+22 {
				t.Fatal("late fragmentation")
			}
		}
		previous = end
	}
}

func TestRecordedTraces(t *testing.T) {
	for _, version := range []string{"go1.26.12", "go1.27.5"} {
		raw, err := os.ReadFile(version + ".interval.json")
		if err != nil {
			t.Fatal(err)
		}
		var r report
		if err := json.Unmarshal(raw, &r); err != nil {
			t.Fatal(err)
		}
		if r.GoVersion != version || len(r.Catalogs) != 2 {
			t.Fatal("archive version or catalog count")
		}
		n, records, wire, extra, frames := 0, 0, 0, 0, 0
		for _, c := range r.Catalogs {
			if len(c.Conditions) != 148 {
				t.Fatal("expected 74 units times two modes")
			}
			for _, v := range c.Conditions {
				seq := schedule(v.Unit, v.Writes, v.DynamicRecordSizingDisabled)
				if !slices.Equal(runs(seq), v.OrderedLengthRuns) || len(seq) != v.Records || v.OrdersChecked != 3 {
					t.Fatalf("different predicted sequence for %s %s unit %d", version, c.Name, v.Unit)
				}
				h := sha256.New()
				total := 0
				for _, size := range seq {
					total += size
					h.Write(be.AppendUint32(nil, uint32(size)))
				}
				if fmt.Sprintf("%x", h.Sum(nil)) != v.TraceSHA256 || total != v.WireBytes || v.ExtraBytes != 22*(v.Records-v.Writes) {
					t.Fatal("digest or cost mismatch")
				}
				n += v.OrdersChecked
				records += v.OrdersChecked * v.Records
				wire += v.OrdersChecked * total
				extra += v.OrdersChecked * v.ExtraBytes
				frames += v.OrdersChecked * v.Frames
			}
		}
		if n != r.Connections || records != r.Records || wire != r.WireBytes || extra != r.ExtraBytes || frames != r.FramesChecked {
			t.Fatal("aggregate mismatch")
		}
	}
}
