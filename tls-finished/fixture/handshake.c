// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Local TLS 1.3 connections over memory BIOs only. No files, sockets or key output.
#include <openssl/ssl.h>
#include <openssl/err.h>
#include <openssl/x509v3.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define MUST(x) do { if (!(x)) { fprintf(stderr, "failed at %d: %s\n", __LINE__, #x); ERR_print_errors_fp(stderr); exit(1); } } while (0)
static const char host[] = "controller.invalid";

static X509 *make_leaf(EVP_PKEY *key){
    X509 *x=X509_new();
    MUST(x && X509_set_version(x,2));
    MUST(ASN1_INTEGER_set(X509_get_serialNumber(x),1));
    MUST(X509_gmtime_adj(X509_getm_notBefore(x),-60));
    MUST(X509_gmtime_adj(X509_getm_notAfter(x),3600));
    MUST(X509_set_pubkey(x,key));
    X509_NAME *name=X509_get_subject_name(x);
    MUST(X509_NAME_add_entry_by_txt(name,"CN",MBSTRING_ASC,(const unsigned char *)host,-1,-1,0));
    MUST(X509_set_issuer_name(x,name));
    X509_EXTENSION *san=X509V3_EXT_conf_nid(NULL,NULL,NID_subject_alt_name,"DNS:controller.invalid");
    MUST(san && X509_add_ext(x,san,-1));
    X509_EXTENSION_free(san);
    MUST(X509_sign(x,key,NULL)>0);
    return x;
}
static void step(SSL *conn){
    if(SSL_is_init_finished(conn)) return;
    int rc=SSL_do_handshake(conn);
    if(rc!=1) MUST(SSL_get_error(conn,rc)==SSL_ERROR_WANT_READ);
}
static long pump(SSL *from,SSL *to){
    char buf[16384];
    long total=0;
    BIO *w=SSL_get_wbio(from);
    while(BIO_pending(w)>0){
        int n=BIO_read(w,buf,sizeof buf);
        MUST(n>0 && BIO_write(SSL_get_rbio(to),buf,n)==n);
        total+=n;
    }
    return total;
}
static void profile(const char *name,const char *keytype,const char *sig,const char *group){
    SSL_CTX *C=SSL_CTX_new(TLS_client_method()),*S=SSL_CTX_new(TLS_server_method());
    MUST(C && S);
    for(int i=0;i<2;i++){
        SSL_CTX *x=i?S:C;
        MUST(SSL_CTX_set_min_proto_version(x,TLS1_3_VERSION));
        MUST(SSL_CTX_set_max_proto_version(x,TLS1_3_VERSION));
        MUST(SSL_CTX_set1_groups_list(x,group));
        MUST(SSL_CTX_set1_sigalgs_list(x,sig));
        MUST(SSL_CTX_set_ciphersuites(x,"TLS_AES_256_GCM_SHA384"));
        SSL_CTX_clear_options(x,SSL_OP_ALLOW_NO_DHE_KEX);
        MUST(SSL_CTX_set_max_early_data(x,0));
    }
    MUST(SSL_CTX_set_num_tickets(S,1));
    EVP_PKEY *key=EVP_PKEY_Q_keygen(NULL,NULL,keytype);
    MUST(key);
    X509 *leaf=make_leaf(key);
    MUST(SSL_CTX_use_certificate(S,leaf) && SSL_CTX_use_PrivateKey(S,key));
    MUST(SSL_CTX_check_private_key(S));
    MUST(X509_STORE_add_cert(SSL_CTX_get_cert_store(C),leaf));
    SSL_CTX_set_verify(C,SSL_VERIFY_PEER,NULL);
    SSL_SESSION *ticket=NULL;
    for(int i=0;i<33;i++){
        int reuse=(i%3)!=0;
        SSL *c=SSL_new(C),*s=SSL_new(S);
        MUST(c && s);
        SSL_set_bio(c,BIO_new(BIO_s_mem()),BIO_new(BIO_s_mem()));
        SSL_set_bio(s,BIO_new(BIO_s_mem()),BIO_new(BIO_s_mem()));
        MUST(SSL_set_tlsext_host_name(c,host));
        MUST(SSL_set1_host(c,host));
        SSL_set_connect_state(c);
        SSL_set_accept_state(s);
        if(reuse) MUST(ticket && SSL_SESSION_is_resumable(ticket) && SSL_set_session(c,ticket));
        long up=0,down=0;
        for(int j=0;j<20 && !(SSL_is_init_finished(c)&&SSL_is_init_finished(s));j++){
            step(c);up+=pump(c,s);
            step(s);down+=pump(s,c);
        }
        MUST(SSL_is_init_finished(c) && SSL_is_init_finished(s));
        MUST(SSL_get_verify_result(c)==X509_V_OK);
        MUST(SSL_version(c)==TLS1_3_VERSION && X509_cmp(SSL_get0_peer_certificate(c),leaf)==0);
        MUST(SSL_session_reused(c)==reuse && SSL_session_reused(s)==reuse);
        const char *g=SSL_get0_group_name(c);
        MUST(g && strcmp(g,group)==0);
        unsigned char tmp[1];
        int rc=SSL_read(c,tmp,sizeof tmp);
        MUST(rc<=0 && SSL_get_error(c,rc)==SSL_ERROR_WANT_READ);
        SSL_SESSION_free(ticket);
        ticket=SSL_get1_session(c);
        MUST(ticket && SSL_SESSION_is_resumable(ticket));
        printf("%s,%s,%s,%d,%d,%ld,%ld\n",name,g,sig,reuse,i2d_X509(leaf,NULL),up,down);
        MUST(SSL_shutdown(c)>=0);pump(c,s);
        MUST(SSL_shutdown(s)>=0);pump(s,c);
        MUST(SSL_shutdown(c)==1);
        SSL_free(c); SSL_free(s);
    }
    SSL_SESSION_free(ticket);
    SSL_CTX_free(C);SSL_CTX_free(S);
    X509_free(leaf);EVP_PKEY_free(key);
}
int main(void){
    fprintf(stderr,"%s\n",OpenSSL_version(OPENSSL_VERSION));
    puts("profile,group,signature_profile,resumed,certificate_der,up,down");
    profile("classical","ED25519","ed25519","x25519");
    profile("hybrid","ED25519","ed25519","X25519MLKEM768");
    profile("pqauth","ML-DSA-65","mldsa65","X25519MLKEM768");
    return 0;
}
