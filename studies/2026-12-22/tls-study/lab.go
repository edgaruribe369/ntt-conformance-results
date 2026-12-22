// Local TLS 1.3 evidence experiment. Edgar Uribe. No remote host argument.
package main

import (
	"bytes"
	"crypto/ecdsa"
	"crypto/elliptic"
	"crypto/rand"
	"crypto/tls"
	"crypto/x509"
	"encoding/binary"
	"encoding/json"
	"encoding/pem"
	"fmt"
	"io"
	"math/big"
	"net"
	"os"
	"runtime"
	"strconv"
	"time"
)

func must(err error) {
	if err != nil {
		panic(err)
	}
}
func require(ok bool, msg string) {
	if !ok {
		panic(msg)
	}
}
func printRow(v any) { must(json.NewEncoder(os.Stdout).Encode(v)) }
func group(s string) tls.CurveID {
	switch s {
	case "X25519":
		return tls.X25519
	case "X25519MLKEM768":
		return tls.X25519MLKEM768
	}
	panic("unknown group")
}

// This hook sees only this program's own first outgoing TLS record. It records
// two public extension fields and retains no message bytes. Fail on a different
// framing or a retry request, rather than treating a missing field as classical.
type localWriter struct {
	net.Conn
	observed bool
	selected uint16
	psk      bool
}

func word(data []byte) int { return int(binary.BigEndian.Uint16(data)) }
func (w *localWriter) Write(b []byte) (int, error) {
	if !w.observed {
		require(len(b) >= 50 && b[0] == 22, "expected a complete handshake record")
		n := word(b[3:5])
		require(len(b) >= 5+n && n >= 44, "unexpected record length")
		h := b[5 : 5+n]
		require(h[0] == 2 && h[1] == 0 && word(h[2:4])+4 == len(h), "need one complete ServerHello")
		// Handshake header, legacy_version, random, legacy_session_id_echo,
		// cipher suite, compression, extensions.
		off := 39 + int(h[38]) + 3
		require(off+2 <= len(h) && word(h[off:])+off+2 == len(h), "unexpected extensions")
		for ext := h[off+2:]; len(ext) > 0; {
			require(len(ext) >= 4, "unexpected extension header")
			kind, size := word(ext), word(ext[2:])
			require(4+size <= len(ext), "unexpected extension length")
			if kind == 51 {
				require(size > 4 && word(ext[6:]) == size-4 && w.selected == 0, "expected one complete server key share")
				w.selected = binary.BigEndian.Uint16(ext[4:6])
			}
			if kind == 41 {
				require(size == 2 && !w.psk, "expected one selected identity")
				w.psk = true
			}
			ext = ext[4+size:]
		}
		require(w.selected != 0, "no current share in this profile")
		w.observed = true
	}
	return w.Conn.Write(b)
}
func server(caPath string, n int) {
	key, e := ecdsa.GenerateKey(elliptic.P256(), rand.Reader)
	must(e)
	now := time.Now()
	cert := &x509.Certificate{SerialNumber: big.NewInt(1), DNSNames: []string{"localhost"}, NotBefore: now.Add(-time.Minute), NotAfter: now.Add(time.Hour), KeyUsage: x509.KeyUsageDigitalSignature, ExtKeyUsage: []x509.ExtKeyUsage{x509.ExtKeyUsageServerAuth}}
	der, e := x509.CreateCertificate(rand.Reader, cert, cert, &key.PublicKey, key)
	must(e)
	must(os.WriteFile(caPath, pem.EncodeToMemory(&pem.Block{Type: "CERTIFICATE", Bytes: der}), 0600))
	cfg := &tls.Config{MinVersion: tls.VersionTLS13, MaxVersion: tls.VersionTLS13, Certificates: []tls.Certificate{{Certificate: [][]byte{der}, PrivateKey: key}}, CurvePreferences: []tls.CurveID{tls.X25519MLKEM768, tls.X25519}}
	lis, e := net.ListenTCP("tcp4", &net.TCPAddr{IP: net.IPv4(127, 0, 0, 1)})
	must(e)
	defer lis.Close()
	printRow(map[string]any{"port": lis.Addr().(*net.TCPAddr).Port})
	for i := 0; i < 2*n; i++ {
		must(lis.SetDeadline(time.Now().Add(15 * time.Second)))
		raw, e := lis.AcceptTCP()
		must(e)
		must(raw.SetDeadline(time.Now().Add(10 * time.Second)))
		w := &localWriter{Conn: raw}
		conn := tls.Server(w, cfg)
		must(conn.Handshake())
		state := conn.ConnectionState()
		require(state.Version == tls.VersionTLS13 && state.HandshakeComplete && uint16(state.CurveID) == w.selected && state.DidResume == w.psk, "server metadata disagree")
		in := make([]byte, 5)
		_, e = io.ReadFull(conn, in)
		must(e)
		require(bytes.Equal(in, []byte("ping\n")), "unexpected request")
		_, e = io.WriteString(conn, "pong\n")
		must(e)
		printRow(map[string]any{"pair": i/2 + 1, "runtime": runtime.Version(), "group": state.CurveID.String(), "share": w.selected, "psk": w.psk, "cipher": tls.CipherSuiteName(state.CipherSuite), "resumed": state.DidResume})
		conn.Close()
	}
}
func client(caPath string, n int, port int, first, second string) {
	pool := x509.NewCertPool()
	p, e := os.ReadFile(caPath)
	must(e)
	require(pool.AppendCertsFromPEM(p), "invalid local certificate")
	for i := 1; i <= n; i++ {
		cache := tls.NewLRUClientSessionCache(1)
		for _, s := range []string{first, second} {
			cfg := &tls.Config{RootCAs: pool, ServerName: "localhost", MinVersion: tls.VersionTLS13, MaxVersion: tls.VersionTLS13, CurvePreferences: []tls.CurveID{group(s)}, ClientSessionCache: cache}
			d := &net.Dialer{Timeout: 10 * time.Second}
			c, e := tls.DialWithDialer(d, "tcp4", fmt.Sprintf("127.0.0.1:%d", port), cfg)
			must(e)
			must(c.SetDeadline(time.Now().Add(10 * time.Second)))
			_, e = io.WriteString(c, "ping\n")
			must(e)
			in := make([]byte, 5)
			_, e = io.ReadFull(c, in)
			must(e)
			state := c.ConnectionState()
			require(state.Version == tls.VersionTLS13 && state.HandshakeComplete && len(state.VerifiedChains) > 0 && bytes.Equal(in, []byte("pong\n")), "client check failed")
			printRow(map[string]any{"pair": i, "runtime": runtime.Version(), "group": state.CurveID.String(), "verified": true, "echo": true, "protocol": "TLSv1.3", "cipher": tls.CipherSuiteName(state.CipherSuite), "resumed": state.DidResume})
			c.Close()
		}
	}
}
func main() {
	require(len(os.Args) == 4 || len(os.Args) == 7, "mode cert-path pairs [port first second]")
	n, e := strconv.Atoi(os.Args[3])
	must(e)
	require(n > 0 && n <= 100, "use 1..100 pairs")
	if os.Args[1] == "server" && len(os.Args) == 4 {
		server(os.Args[2], n)
		return
	}
	require(os.Args[1] == "client" && len(os.Args) == 7, "unknown mode")
	port, e := strconv.Atoi(os.Args[4])
	must(e)
	require(port > 0 && port <= 65535, "port range")
	client(os.Args[2], n, port, os.Args[5], os.Args[6])
}
