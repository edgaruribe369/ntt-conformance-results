// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
#include <openssl/ssl.h>
#include <openssl/err.h>
#include <openssl/x509v3.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define MUST(x) do { if (!(x)) { fprintf(stderr, "failed at %d: %s\n", __LINE__, #x); ERR_print_errors_fp(stderr); exit(1); } } while (0)
static const char host[] = "controller.invalid";
static void step(SSL *conn){
    if(SSL_is_init_finished(conn)) return;
    int rc=SSL_do_handshake(conn);
    if(rc!=1) MUST(SSL_get_error(conn,rc)==SSL_ERROR_WANT_READ);
}
static void extension(X509 *cert, int nid, const char *value){
    X509_EXTENSION *ext=X509V3_EXT_conf_nid(NULL,NULL,nid,value);
    MUST(ext && X509_add_ext(cert,ext,-1));
    X509_EXTENSION_free(ext);
}
static X509 *issue(const char *cn, int id, EVP_PKEY *subject,
                   X509 *issuer, EVP_PKEY *signing, int is_ca){
    X509 *x=X509_new();
    MUST(x && X509_set_version(x,2));
    MUST(ASN1_INTEGER_set(X509_get_serialNumber(x),id));
    MUST(ASN1_TIME_set_string_X509(X509_getm_notBefore(x),"20260101000000Z"));
    MUST(ASN1_TIME_set_string_X509(X509_getm_notAfter(x),"20270101000000Z"));
    MUST(X509_set_pubkey(x,subject));
    X509_NAME *name=X509_get_subject_name(x);
    MUST(X509_NAME_add_entry_by_txt(name,"CN",MBSTRING_ASC,(const unsigned char *)cn,-1,-1,0));
    MUST(X509_set_issuer_name(x,issuer?X509_get_subject_name(issuer):name));
    extension(x,NID_basic_constraints,is_ca?"critical,CA:TRUE":"critical,CA:FALSE");
    extension(x,NID_key_usage,is_ca?"critical,keyCertSign,cRLSign":"critical,digitalSignature");
    if(!is_ca){
        extension(x,NID_subject_alt_name,"DNS:controller.invalid");
        extension(x,NID_ext_key_usage,"serverAuth");
    }
    MUST(X509_sign(x,signing,NULL)>0);
    return x;
}
/* QUIC TLS interface over local queues. No packet layer or key logging. */
typedef struct Side {
    struct Side *peer;
    unsigned char stream[4][32768];
    size_t len[4],offset[4];
    unsigned rd,wr;
    int params,server;
} Side;
static const unsigned char ctp[]={15,8,1,2,3,4,5,6,7,8};
static const unsigned char stp[]={15,8,11,12,13,14,15,16,17,18,0,8,21,22,23,24,25,26,27,28};
static const unsigned char proto[]={2,'h','3'};
static int select_proto(SSL *s,const unsigned char **out,unsigned char *n,
                        const unsigned char *in,unsigned len,void *arg){
    MUST(len==3 && memcmp(in,proto,3)==0);*out=in+1;*n=2;return SSL_TLSEXT_ERR_OK;
}
static int send_data(SSL *s,const unsigned char *buf,size_t n,size_t *used,void *arg){
    Side *p=arg;unsigned l=p->wr;
    MUST(l<4 && n<=sizeof(p->stream[l])-p->len[l]);
    memcpy(p->stream[l]+p->len[l],buf,n);p->len[l]+=n; *used=n;return 1;
}
static int receive(SSL *s,const unsigned char **buf,size_t *n,void *arg){
    Side *r=arg,*w=r->peer;unsigned l=r->rd;
    MUST(l<4 && w->len[l]>=r->offset[l]);
    *n=w->len[l]-r->offset[l]; *buf=*n?w->stream[l]+r->offset[l]:NULL;return 1;
}
static int release(SSL *s,size_t n,void *arg){
    Side *r=arg; r->offset[r->rd]+=n;return 1;
}
static int level(SSL *s,uint32_t l,int dir,const unsigned char *key,size_t n,void *arg){
    Side *p=arg; MUST(l==2||l==3);
    if(dir)p->wr=l;else p->rd=l;return 1;
}
static int params(SSL *s,const unsigned char *buf,size_t n,void *arg){
    Side *p=arg; MUST(n==(p->server?sizeof(ctp):sizeof(stp)));
    MUST(!memcmp(buf,p->server?ctp:stp,n));p->params++;return 1;
}
static int alert(SSL *s,unsigned char code,void *arg){
    fprintf(stderr,"alert %u\n",code);return 1;
}
#define CB(k,f) {OSSL_FUNC_SSL_QUIC_TLS_##k,(void (*)(void)) f}
static const OSSL_DISPATCH methods[]={
    CB(CRYPTO_SEND,send_data),CB(CRYPTO_RECV_RCD,receive),CB(CRYPTO_RELEASE_RCD,release),
    CB(YIELD_SECRET,level),CB(GOT_TRANSPORT_PARAMS,params),CB(ALERT,alert),{0,NULL}
};
static unsigned msg(Side *p,int l,size_t *pos,int type){
    const unsigned char *b=p->stream[l]+*pos;
    MUST(*pos+4<=p->len[l] && b[0]==type);
    unsigned n=4+(b[1]<<16)+(b[2]<<8)+b[3];
    *pos+=n; MUST(*pos<=p->len[l]);return n;
}
static void run(const char *alg,int chain){
    EVP_PKEY *a=EVP_PKEY_Q_keygen(NULL,NULL,alg);
    EVP_PKEY *b=EVP_PKEY_Q_keygen(NULL,NULL,alg);
    EVP_PKEY *k=EVP_PKEY_Q_keygen(NULL,NULL,alg);MUST(a && b && k);
    X509 *root=issue("root",1,a,NULL,a,1),*issuer=issue("issuer",2,b,root,a,1);
    X509 *leaf=issue(host,3,k,chain?issuer:root,chain?b:a,0);
    SSL_CTX *cc=SSL_CTX_new(TLS_client_method()),*sc=SSL_CTX_new(TLS_server_method());MUST(cc&&sc);
    MUST(X509_STORE_add_cert(SSL_CTX_get_cert_store(cc),root));
    SSL_CTX_set_verify(cc,SSL_VERIFY_PEER,NULL);
    SSL_CTX_set_alpn_select_cb(sc,select_proto,NULL);
    MUST(SSL_CTX_set_num_tickets(sc,0));
    MUST(SSL_CTX_use_certificate(sc,leaf)&&SSL_CTX_use_PrivateKey(sc,k));
    if(chain) MUST(SSL_CTX_add1_chain_cert(sc,issuer));
    SSL *c=SSL_new(cc),*s=SSL_new(sc); MUST(c&&s);
    Side cl={0},sv={0};cl.peer=&sv;sv.peer=&cl;sv.server=1;
    for(int i=0;i<2;i++){
        SSL *t=i?s:c;
        MUST(SSL_set_min_proto_version(t,TLS1_3_VERSION)&&SSL_set_max_proto_version(t,TLS1_3_VERSION));
        MUST(SSL_set1_groups_list(t,"X25519MLKEM768"));
        MUST(SSL_set1_sigalgs_list(t,"mldsa44:mldsa65:mldsa87"));
        MUST(SSL_set_ciphersuites(t,"TLS_AES_256_GCM_SHA384"));
        SSL_clear_options(t,SSL_OP_ENABLE_MIDDLEBOX_COMPAT);
        MUST(SSL_set_quic_tls_cbs(t,methods,i?&sv:&cl));
        MUST(SSL_set_quic_tls_transport_params(t,i?stp:ctp,i?sizeof(stp):sizeof(ctp)));
    }
    X509_VERIFY_PARAM_set_time(SSL_get0_param(c),1780272000);
    MUST(SSL_set_alpn_protos(c,proto,sizeof(proto))==0);
    MUST(SSL_set_tlsext_host_name(c,host)&&SSL_set1_host(c,host));
    SSL_set_connect_state(c); SSL_set_accept_state(s);
    step(c); step(s); step(c); step(s);
    MUST(SSL_is_init_finished(c)&&SSL_is_init_finished(s)&&SSL_get_verify_result(c)==X509_V_OK);
    MUST(!X509_cmp(SSL_get0_peer_certificate(c),leaf));
    MUST(cl.params==1&&sv.params==1&&!strcmp(SSL_get0_group_name(c),"X25519MLKEM768"));
    size_t i=0; unsigned ch=msg(&cl,0,&i,1); MUST(i==cl.len[0]);
    i=0;unsigned sh=msg(&sv,0,&i,2); MUST(i==sv.len[0]);
    i=0;unsigned ee=msg(&sv,2,&i,8);
    unsigned cm=msg(&sv,2,&i,11);
    unsigned cv=msg(&sv,2,&i,15);
    unsigned fin=msg(&sv,2,&i,20);MUST(i==sv.len[2]);
    i=0; MUST(msg(&cl,2,&i,20)==52&&i==cl.len[2]);
    int l=i2d_X509(leaf,NULL),j=chain?i2d_X509(issuer,NULL):0;
    MUST(cm==8u+5u*(1+chain)+l+j);
    printf("%s,%d,%u,%u,%u,%u,%u,%u,%d,%d,%d\n",alg,chain,ch,sh,ee,cm,cv,fin,l,j,i2d_PUBKEY(k,NULL));
    SSL_free(c); SSL_free(s);SSL_CTX_free(cc);SSL_CTX_free(sc);
    X509_free(root);X509_free(issuer);X509_free(leaf);
    EVP_PKEY_free(a);EVP_PKEY_free(b);EVP_PKEY_free(k);
}
int main(void){
    fprintf(stderr,"%s\n",OpenSSL_version(OPENSSL_VERSION));
    puts("algorithm,intermediate,CH,SH,EE,Certificate,CV,Finished,leaf,issuer,spki");
    for(int j=0;j<2;j++){run("ML-DSA-44",j);run("ML-DSA-65",j);run("ML-DSA-87",j);}
    return 0;
}
