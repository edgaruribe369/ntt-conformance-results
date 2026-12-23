// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe

// Replay repeated-unit application framing on authenticated TLS 1.3 in memory.
// No network sockets or trust-store changes. Only aggregate lengths are saved.
package main

import (
	"bufio"
	"bytes"
	"crypto/ecdsa"
	"crypto/elliptic"
	"crypto/rand"
	"crypto/sha256"
	"crypto/tls"
	"crypto/x509"
	"encoding/base64"
	"encoding/binary"
	"encoding/json"
	"encoding/pem"
	"flag"
	"fmt"
	"io"
	"math/big"
	"net"
	"os"
	"runtime"
	"slices"
	"sort"
	"strconv"
	"strings"
	"time"
)

const (
	bundleHash  = "bb92c6ac31c92f4f553bffd6bf093db02c858c23e111b0b4df9bafa3fdbe00d1"
	seed        = 20261223
	target      = 128 * 1024
	objectLimit = 8 << 20
	overhead    = 22
)

var units = []int{121, 256, 306, 512, 823, 1024, 2048, 4096, 8192, 16384}
var be = binary.BigEndian

func must(e error) {
	if e != nil {
		panic(e)
	}
}
func insist(ok bool, s string) {
	if !ok {
		panic(s)
	}
}
func digest(b []byte) string { return fmt.Sprintf("%x", sha256.Sum256(b)) }

func certifi(path string) [][]byte {
	data, err := os.ReadFile(path)
	must(err)
	insist(digest(data) == bundleHash, "unexpected Certifi input")
	var out [][]byte
	for {
		block, rest := pem.Decode(data)
		if block == nil {
			break
		}
		insist(block.Type == "CERTIFICATE", "unexpected PEM block")
		out = append(out, block.Bytes)
		data = rest
	}
	insist(len(out) == 113, "Certifi count")
	return out
}
func extras(path string) [][]byte {
	f, e := os.Open(path)
	must(e)
	defer f.Close()
	var out [][]byte
	s := bufio.NewScanner(f)
	s.Buffer(nil, base64.StdEncoding.EncodedLen(objectLimit)+2)
	for s.Scan() {
		data, e := base64.StdEncoding.Strict().DecodeString(s.Text())
		must(e)
		out = append(out, data)
	}
	must(s.Err())
	return out
}

func catalogInfo(objects [][]byte) (int, string) {
	h := sha256.New()
	size := 0
	for _, v := range objects {
		insist(len(v) > 0 && len(v) <= objectLimit, "payload size outside test scope")
		h.Write(be.AppendUint32(nil, uint32(len(v))))
		h.Write(v)
		size += len(v) + 4
	}
	insist(size > 0, "empty catalog")
	return size, fmt.Sprintf("%x", h.Sum(nil))
}

// Sort by SHA256(seed || index) for a reproducible permutation across runtimes.
func permute(objects [][]byte, order string) [][]byte {
	x := slices.Clone(objects)
	switch order {
	case "reverse":
		slices.Reverse(x)
	case "shuffle":
		ids := make([]int, len(x))
		keys := make([][32]byte, len(x))
		for j := range x {
			ids[j] = j
			keys[j] = sha256.Sum256(be.AppendUint32(be.AppendUint64(nil, seed), uint32(j)))
		}
		sort.SliceStable(ids, func(a, b int) bool {
			u, v := keys[ids[a]], keys[ids[b]]
			return bytes.Compare(u[:], v[:]) < 0
		})
		for j, i := range ids {
			x[j] = objects[i]
		}
	case "original":
	default:
		panic("unknown order")
	}
	return x
}

// Capture wire bytes independently of how the TLS implementation splits writes.
type capture struct {
	net.Conn
	enabled bool
	wire    bytes.Buffer
}

func (c *capture) Write(p []byte) (int, error) {
	n, err := c.Conn.Write(p)
	if c.enabled {
		c.wire.Write(p[:n])
	}
	return n, err
}

// A new ephemeral test identity is authenticated on every connection. Catalog
// bytes are opaque application inputs. They are never used to establish trust.
func handshake(disabled bool) (*tls.Conn, *tls.Conn, *capture, net.Conn, net.Conn) {
	const name = "loopback.invalid"
	key, err := ecdsa.GenerateKey(elliptic.P256(), rand.Reader)
	must(err)
	now := time.Now()
	template := &x509.Certificate{
		SerialNumber: big.NewInt(1), NotBefore: now.Add(-time.Hour), NotAfter: now.Add(time.Hour),
		DNSNames: []string{name}, KeyUsage: x509.KeyUsageDigitalSignature,
		ExtKeyUsage: []x509.ExtKeyUsage{x509.ExtKeyUsageServerAuth},
	}
	der, err := x509.CreateCertificate(rand.Reader, template, template, &key.PublicKey, key)
	must(err)
	leaf, err := x509.ParseCertificate(der)
	must(err)
	pool := x509.NewCertPool()
	pool.AddCert(leaf)
	srv, cli := net.Pipe()
	deadline := time.Now().Add(45 * time.Second)
	must(srv.SetDeadline(deadline))
	must(cli.SetDeadline(deadline))
	tap := &capture{Conn: srv}
	server := tls.Server(tap, &tls.Config{
		MinVersion: tls.VersionTLS13, MaxVersion: tls.VersionTLS13,
		DynamicRecordSizingDisabled: disabled, SessionTicketsDisabled: true,
		Certificates: []tls.Certificate{{Certificate: [][]byte{der}, PrivateKey: key}},
	})
	client := tls.Client(cli, &tls.Config{
		MinVersion: tls.VersionTLS13, MaxVersion: tls.VersionTLS13,
		ServerName: name, RootCAs: pool, SessionTicketsDisabled: true,
	})
	done := make(chan error, 1)
	go func() { done <- server.Handshake() }()
	must(client.Handshake())
	must(<-done)
	st := client.ConnectionState()
	insist(st.Version == tls.VersionTLS13 && !st.DidResume && len(st.VerifiedChains) > 0 &&
		bytes.Equal(st.PeerCertificates[0].Raw, der), "unexpected connection state")
	return server, client, tap, srv, cli
}

func send(w io.Writer, x [][]byte, unit, passes int) int {
	n := 0
	for range passes {
		for _, blob := range x {
			padded := make([]byte, ((4+len(blob)+unit-1)/unit)*unit)
			be.PutUint32(padded, uint32(len(blob)))
			copy(padded[4:], blob)
			for len(padded) > 0 {
				k, e := w.Write(padded[:unit])
				must(e)
				insist(k == unit, "short application write")
				padded = padded[unit:]
				n++
			}
		}
	}
	return n
}

// The receiver is not given the catalog, frame count, sender's write boundaries,
// record lengths or object order. Parse until the TLS close notification.
func receive(r io.Reader, unit int) [][]byte {
	var out [][]byte
	var head [4]byte
	for {
		_, e := io.ReadFull(r, head[:])
		if e == io.EOF {
			return out
		}
		must(e)
		n := int(be.Uint32(head[:]))
		insist(n > 0 && n <= objectLimit, "decoded length outside scope")
		data := make([]byte, n)
		_, e = io.ReadFull(r, data)
		must(e)
		left := (4 + n) % unit
		if left != 0 {
			pad := make([]byte, unit-left)
			_, e = io.ReadFull(r, pad)
			must(e)
			for _, b := range pad {
				insist(b == 0, "nonzero fill")
			}
		}
		out = append(out, data)
	}
}

func recordSizes(wire []byte) []int {
	var out []int
	for len(wire) > 0 {
		insist(len(wire) >= 5 && wire[0] == 23 && be.Uint16(wire[1:]) == 0x303, "invalid record header")
		n := int(be.Uint16(wire[3:])) + 5
		insist(n > overhead && n <= len(wire), "record size")
		out = append(out, n)
		wire = wire[n:]
	}
	return out
}

type trace struct {
	Unit                                                       int
	DynamicRecordSizingDisabled                                bool
	Cipher                                                     string
	Frames, Writes, Records, PaddedApplicationBytes, WireBytes int
	PredictedWireBytes, ExtraRecords, ExtraBytes               int
	RecordsPerWriteRuns                                        [][2]int
	OrderedLengthRuns                                          [][2]int
	TraceSHA256                                                string
	OrdersChecked                                              int
}

func runs(x []int) [][2]int {
	var pairs [][2]int
	for _, v := range x {
		i := len(pairs) - 1
		if i >= 0 && pairs[i][0] == v {
			pairs[i][1]++
		} else {
			pairs = append(pairs, [2]int{v, 1})
		}
	}
	return pairs
}

func replay(x [][]byte, unit, passes int, disabled bool) (trace, []int) {
	server, client, tap, srv, cli := handshake(disabled)
	defer srv.Close()
	defer cli.Close()
	done := make(chan int, 1)
	go func() {
		tap.enabled = true
		writes := send(server, x, unit, passes)
		tap.enabled = false
		must(server.CloseWrite())
		done <- writes
	}()
	got := receive(client, unit)
	writes := <-done
	insist(len(got) == passes*len(x), "decoded frame count")
	for i, v := range got {
		insist(bytes.Equal(v, x[i%len(x)]), "object mismatch")
	}
	sizes := recordSizes(tap.wire.Bytes())
	wire := tap.wire.Len()
	insist(writes*unit+len(sizes)*overhead == wire, "total expansion differs from model")
	h := sha256.New()
	var pieces []int
	remaining, count := unit, 0
	for _, n := range sizes {
		h.Write(be.AppendUint32(nil, uint32(n)))
		count++
		remaining -= n - overhead
		insist(remaining >= 0, "record crosses application writes")
		if remaining == 0 {
			pieces = append(pieces, count)
			remaining, count = unit, 0
		}
	}
	insist(len(pieces) == writes && count == 0, "incomplete application write")
	if disabled {
		insist(len(sizes) == writes, "unexpected fragmentation when dynamic sizing disabled")
	}
	return trace{
		Unit: unit, DynamicRecordSizingDisabled: disabled, Cipher: tls.CipherSuiteName(client.ConnectionState().CipherSuite),
		Frames: len(got), Writes: writes, Records: len(sizes), PaddedApplicationBytes: writes * unit, WireBytes: wire,
		PredictedWireBytes: writes * (unit + overhead), ExtraRecords: len(sizes) - writes, ExtraBytes: wire - writes*(unit+overhead),
		RecordsPerWriteRuns: runs(pieces), OrderedLengthRuns: runs(sizes), TraceSHA256: fmt.Sprintf("%x", h.Sum(nil)),
	}, sizes
}

type catalog struct {
	Name                        string
	Objects, FrameBytes, Passes int
	OrderSHA256                 map[string]string
	Conditions                  []trace
}
type report struct {
	GoVersion, Scope, Format                                                                               string
	Seed, MinimumFrameBytes                                                                                int
	Catalogs                                                                                               []catalog
	Connections, PermutationsCompared, FramesChecked, Writes, Records, WireBytes, ExtraRecords, ExtraBytes int
}

func (r *report) run(name string, blobs [][]byte) {
	n, _ := catalogInfo(blobs)
	c := catalog{Name: name, Objects: len(blobs), FrameBytes: n, Passes: (target + n - 1) / n, OrderSHA256: map[string]string{}}
	var orders [][][]byte
	for _, o := range []string{"original", "reverse", "shuffle"} {
		order := permute(blobs, o)
		_, c.OrderSHA256[o] = catalogInfo(order)
		orders = append(orders, order)
	}
	for _, unit := range units {
		for _, disabled := range []bool{false, true} {
			var ref []int
			var row trace
			for i, order := range orders {
				trial, sizes := replay(order, unit, c.Passes, disabled)
				if i == 0 {
					ref, row = sizes, trial
				} else {
					insist(slices.Equal(sizes, ref) && trial.Cipher == row.Cipher, "ordered length or cipher mismatch")
					r.PermutationsCompared++
				}
				r.Connections++
				r.FramesChecked += trial.Frames
				r.Writes += trial.Writes
				r.Records += trial.Records
				r.WireBytes += trial.WireBytes
				r.ExtraRecords += trial.ExtraRecords
				r.ExtraBytes += trial.ExtraBytes
				row.OrdersChecked++
			}
			c.Conditions = append(c.Conditions, row)
		}
	}
	r.Catalogs = append(r.Catalogs, c)
}

func main() {
	pemFile := flag.String("certifi", "../data/cacert.pem", "pinned Certifi bundle")
	other := flag.String("other", "", "optional file containing one standard base64 object per line")
	label := flag.String("name", "other", "public label for the additional corpus")
	extra := flag.String("extra", "", "optional additional application units, comma separated")
	flag.Parse()
	if *extra != "" {
		for _, s := range strings.Split(*extra, ",") {
			n, e := strconv.Atoi(strings.TrimSpace(s))
			must(e)
			insist(n > 0 && n <= 16384, "unit outside scope")
			units = append(units, n)
		}
		slices.Sort(units)
		units = slices.Compact(units)
	}
	r := report{GoVersion: runtime.Version(), Seed: seed, MinimumFrameBytes: target,
		Scope:  "Local TLS 1.3 application traffic only. Fresh authenticated net.Pipe connections. Excludes handshake and shutdown. Each condition shows one trace after exact comparisons with its reverse and shuffle. Grand totals include all three.",
		Format: "OrderSHA256 covers a single unpadded pass with u32be payload lengths. TraceSHA256 covers consecutive u32be full record lengths. Runs are [value, repetitions]. PredictedWireBytes uses one record per write and 22 extra bytes per record.",
	}
	r.run("certifi", certifi(*pemFile))
	if *other != "" {
		r.run(*label, extras(*other))
	}
	j := json.NewEncoder(os.Stdout)
	j.SetIndent("", "  ")
	must(j.Encode(r))
}
