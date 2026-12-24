/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 Edgar Uribe
 * Fully local TLS 1.3 test fixture using paired in-memory BIOs.
 * No network connections or persisted secrets. Synthetic credentials only.
 */
#include <openssl/ssl.h>
#include <openssl/err.h>
#include <openssl/evp.h>
#include <openssl/x509v3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char *HOST = "local-migration-fixture.invalid";
static const char *GROUPS[4] = {"X25519", "X25519MLKEM768:X25519", "X25519MLKEM768", "X25519:X25519MLKEM768"};
static const char *SIGS[4] = {"ecdsa_secp256r1_sha256", "mldsa65:ecdsa_secp256r1_sha256", "mldsa65", "ecdsa_secp256r1_sha256:mldsa65"};
static const char *STAGES = "LTPW";

static void fail(const char *what) {
    fprintf(stderr, "fixture setup error: %s\n", what);
    ERR_print_errors_fp(stderr);
    exit(2);
}
#define CHECK(x) do { if (!(x)) fail(#x); } while (0)

typedef struct { EVP_PKEY *root_key, *leaf_key; X509 *root, *leaf; } Credential;

static EVP_PKEY *keygen(int pq) {
    EVP_PKEY *k = NULL;
    EVP_PKEY_CTX *ctx = EVP_PKEY_CTX_new_from_name(NULL, pq ? "ML-DSA-65" : "EC", NULL);
    CHECK(ctx != NULL);
    CHECK(EVP_PKEY_keygen_init(ctx) == 1);
    if (!pq) CHECK(EVP_PKEY_CTX_set_group_name(ctx, "prime256v1") == 1);
    CHECK(EVP_PKEY_generate(ctx, &k) == 1);
    EVP_PKEY_CTX_free(ctx);
    return k;
}
static void ext(X509 *x, X509 *issuer, int nid, const char *value) {
    X509V3_CTX ctx;
    X509V3_set_ctx_nodb(&ctx);
    X509V3_set_ctx(&ctx, issuer ? issuer : x, x, NULL, NULL, 0);
    X509_EXTENSION *e = X509V3_EXT_conf_nid(NULL, &ctx, nid, value);
    CHECK(e && X509_add_ext(x, e, -1) == 1);
    X509_EXTENSION_free(e);
}
static X509 *cert(EVP_PKEY *key, X509 *issuer, EVP_PKEY *signer, int pq, long serial) {
    X509 *x = X509_new();
    CHECK(x && X509_set_version(x, 2) == 1);
    CHECK(ASN1_INTEGER_set(X509_get_serialNumber(x), serial) == 1);
    CHECK(X509_gmtime_adj(X509_getm_notBefore(x), -300) != NULL);
    CHECK(X509_gmtime_adj(X509_getm_notAfter(x), 3600) != NULL);
    CHECK(X509_set_pubkey(x, key) == 1);
    X509_NAME *name = X509_get_subject_name(x);
    const char *cn = issuer ? HOST : (pq ? "Local ML-DSA fixture root" : "Local ECDSA fixture root");
    CHECK(X509_NAME_add_entry_by_txt(name, "CN", MBSTRING_ASC, (const unsigned char *)cn, -1, -1, 0) == 1);
    CHECK(X509_set_issuer_name(x, issuer ? X509_get_subject_name(issuer) : name) == 1);
    if (issuer) {
        ext(x, issuer, NID_basic_constraints, "critical,CA:FALSE");
        ext(x, issuer, NID_key_usage, "critical,digitalSignature");
        ext(x, issuer, NID_ext_key_usage, "serverAuth");
        ext(x, issuer, NID_subject_alt_name, "DNS:local-migration-fixture.invalid");
        ext(x, issuer, NID_authority_key_identifier, "keyid:always");
    } else {
        ext(x, NULL, NID_basic_constraints, "critical,CA:TRUE,pathlen:0");
        ext(x, NULL, NID_key_usage, "critical,keyCertSign,cRLSign");
        ext(x, NULL, NID_subject_key_identifier, "hash");
    }
    CHECK(X509_sign(x, signer, pq ? NULL : EVP_sha256()) > 0);
    return x;
}
static Credential credential(int pq) {
    Credential c = {0};
    c.root_key = keygen(pq);
    c.leaf_key = keygen(pq);
    c.root = cert(c.root_key, NULL, c.root_key, pq, pq ? 3 : 1);
    c.leaf = cert(c.leaf_key, c.root, c.root_key, pq, pq ? 4 : 2);
    return c;
}
static void drop_cred(Credential *c) {
    X509_free(c->leaf); X509_free(c->root);
    EVP_PKEY_free(c->leaf_key); EVP_PKEY_free(c->root_key);
}
static SSL_CTX *context(int server, int k, int a, Credential *ec, Credential *pq) {
    SSL_CTX *ctx = SSL_CTX_new(TLS_method());
    CHECK(ctx != NULL);
    CHECK(SSL_CTX_set_min_proto_version(ctx, TLS1_3_VERSION) == 1);
    CHECK(SSL_CTX_set_max_proto_version(ctx, TLS1_3_VERSION) == 1);
    CHECK(SSL_CTX_set1_groups_list(ctx, GROUPS[k]) == 1);
    CHECK(SSL_CTX_set1_sigalgs_list(ctx, SIGS[a]) == 1);
    /* Avoid stale or resumed sessions, and explicit application early data. */
    SSL_CTX_set_session_cache_mode(ctx, SSL_SESS_CACHE_OFF);
    SSL_CTX_set_options(ctx, SSL_OP_NO_TICKET);
    CHECK(SSL_CTX_set_num_tickets(ctx, 0) == 1);
    CHECK(SSL_CTX_set_max_early_data(ctx, 0) == 1);
    if (server) {
        if (a != 2) CHECK(SSL_CTX_use_cert_and_key(ctx, ec->leaf, ec->leaf_key, NULL, 1) == 1);
        if (a != 0) CHECK(SSL_CTX_use_cert_and_key(ctx, pq->leaf, pq->leaf_key, NULL, 1) == 1);
    } else {
        SSL_CTX_set_verify(ctx, SSL_VERIFY_PEER, NULL);
        X509_STORE *store = SSL_CTX_get_cert_store(ctx);
        if (a != 2) CHECK(X509_STORE_add_cert(store, ec->root) == 1);
        if (a != 0) CHECK(X509_STORE_add_cert(store, pq->root) == 1);
    }
    return ctx;
}
static int step(SSL *ssl, int *done) {
    if (*done) return 1;
    int r = SSL_do_handshake(ssl);
    if (r == 1) { *done = 1; return 1; }
    int e = SSL_get_error(ssl, r);
    return e == SSL_ERROR_WANT_READ || e == SSL_ERROR_WANT_WRITE;
}
static const char *safe(const char *s) { return s ? s : "-"; }
static const char *keytype(X509 *x) {
    EVP_PKEY *p = x ? X509_get0_pubkey(x) : NULL;
    if (!p) return "-";
    if (EVP_PKEY_is_a(p, "ML-DSA-65")) return "ML-DSA-65";
    if (EVP_PKEY_is_a(p, "EC")) return "EC";
    return safe(EVP_PKEY_get0_type_name(p));
}
static const char *sigtype(X509 *x) {
    const char *n = x ? OBJ_nid2sn(X509_get_signature_nid(x)) : NULL;
    return safe(n);
}
static int probe(int trial, int ck, int ca, int sk, int sa, Credential *ec, Credential *pq) {
    SSL_CTX *cc = context(0, ck, ca, ec, pq), *sc = context(1, sk, sa, ec, pq);
    SSL *c = SSL_new(cc), *s = SSL_new(sc);
    CHECK(c && s);
    CHECK(SSL_set1_host(c, HOST) == 1);
    CHECK(SSL_set_tlsext_host_name(c, HOST) == 1);
    BIO *cb = NULL, *sb = NULL;
    CHECK(BIO_new_bio_pair(&cb, 262144, &sb, 262144) == 1);
    SSL_set_bio(c, cb, cb);
    SSL_set_bio(s, sb, sb);
    SSL_set_connect_state(c); SSL_set_accept_state(s);
    int cd = 0, sd = 0, ok = 1;
    ERR_clear_error();
    for (int i=0; i<100 && !(cd && sd); i++) {
        if (!step(c, &cd) || !step(s, &sd)) { ok = 0; break; }
    }
    ok = ok && cd && sd;
    const char *group = "-", *handshake_sig = "-", *leaf_key = "-", *leaf_sig = "-", *root_key = "-", *root_sig = "-";
    int valid = 0, exchanged = 0, hybrid = 0, pq_auth = 0, chain_len = 0, resumed = -1;
    if (ok) {
        const char *sig = NULL;
        group = safe(SSL_get0_group_name(c));
        if (SSL_get0_peer_signature_name(c, &sig) == 1) handshake_sig = safe(sig);
        X509 *peer = SSL_get0_peer_certificate(c);
        STACK_OF(X509) *chain = SSL_get0_verified_chain(c);
        chain_len = chain ? sk_X509_num(chain) : 0;
        X509 *root = chain_len > 0 ? sk_X509_value(chain, chain_len-1) : NULL;
        leaf_key = keytype(peer); leaf_sig = sigtype(peer);
        root_key = keytype(root); root_sig = sigtype(root);
        valid = peer && chain_len == 2 && SSL_get_verify_result(c) == X509_V_OK
            && X509_check_host(peer, HOST, 0, 0, NULL) == 1
            && X509_verify(peer, X509_get0_pubkey(root)) == 1
            && X509_verify(root, X509_get0_pubkey(root)) == 1;
        resumed = SSL_session_reused(c);
        hybrid = strcmp(group, "X25519MLKEM768") == 0;
        /* Require actual handshake authentication and the entire verified
         * synthetic two-certificate path to use ML-DSA, not merely leaf type. */
        pq_auth = valid && strcmp(handshake_sig, "mldsa65") == 0
            && strcmp(leaf_key, "ML-DSA-65") == 0
            && strcmp(root_key, "ML-DSA-65") == 0
            && X509_get_signature_nid(peer) == NID_ML_DSA_65
            && X509_get_signature_nid(root) == NID_ML_DSA_65;
        const unsigned char msg[] = "synthetic-application-record";
        unsigned char out[sizeof(msg)];
        size_t got = 0, written = 0;
        exchanged = SSL_write_ex(c, msg, sizeof(msg), &written) == 1
            && written == sizeof(msg)
            && SSL_read_ex(s, out, sizeof(out), &got) == 1
            && got == sizeof(msg) && memcmp(msg,out,sizeof(msg)) == 0;
        size_t returned = 0, response_written = 0;
        const unsigned char response[] = "fixture-server-response";
        unsigned char response_out[sizeof(response)];
        exchanged = exchanged
            && SSL_write_ex(s, response, sizeof(response), &response_written) == 1
            && response_written == sizeof(response)
            && SSL_read_ex(c, response_out, sizeof(response_out), &returned) == 1
            && returned == sizeof(response)
            && memcmp(response,response_out,sizeof(response)) == 0;
    }
    /* A fixture row passes confidentiality/auth requirements only if the
     * complete trusted handshake and application record succeeded. */
    int available = ok && valid && exchanged && resumed == 0;
    unsigned long err = ERR_peek_last_error();
    const char *reason = !ok && err ? ERR_reason_error_string(err) : "-";
    printf("%d,%c,%c,%c,%c,%d,%d,%d,%d,%s,%s,%s,%s,%s,%s,%d,%d,%d,%d,%s\n",
        trial, STAGES[ck],STAGES[ca],STAGES[sk],STAGES[sa],
        ok,valid,exchanged,resumed,group,handshake_sig,leaf_key,leaf_sig,root_key,root_sig,
        chain_len,available,available&&hybrid,available&&pq_auth,safe(reason));
    SSL_free(c);SSL_free(s);SSL_CTX_free(cc);SSL_CTX_free(sc);ERR_clear_error();
    return available;
}
int main(int argc, char **argv) {
    int repeats = argc > 1 ? atoi(argv[1]) : 5;
    if (repeats < 1 || repeats > 100 || argc > 3) return 2;
    int stages = argc == 3 && strcmp(argv[2], "priority") == 0 ? 4 : 3;
    if (argc == 3 && stages != 4) return 2;
    printf("trial,client_kex,client_auth,server_kex,server_auth,tls_handshake,certificate_verified,app_record,resumed,selected_group,tls_signature,leaf_key,leaf_signature,root_key,root_signature,verified_chain_length,available,hybrid_kex,pq_auth,error_reason\n");
    for (int trial=0; trial<repeats; trial++) {
        Credential ec = credential(0), pq = credential(1);
        for (int ck=0; ck<stages; ck++) for (int ca=0; ca<stages; ca++)
            for (int sk=0; sk<stages; sk++) for (int sa=0; sa<stages; sa++) probe(trial,ck,ca,sk,sa,&ec,&pq);
        drop_cred(&ec); drop_cred(&pq);
    }
    fprintf(stderr, "fixture: %s; %d trials, %d cells; in-memory BIOs\n", OpenSSL_version(OPENSSL_VERSION),repeats,repeats*stages*stages*stages*stages);
    return 0;
}
