// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Reuse the parent memory BIO, check, and self-signed leaf helpers.
#define main parent_main
#include "handshake.c"
#undef main

struct observed_messages { unsigned count[256]; int offered; };
static int observe_psk(SSL *s, int *alert, void *arg){
  (void)alert; (void)arg;
  struct observed_messages *mark=SSL_get_app_data(s);
  MUST(mark);
  const unsigned char *ext=NULL; size_t len=0;
  int offered=SSL_client_hello_get0_ext(s,TLSEXT_TYPE_psk,&ext,&len);
  MUST(!offered || (ext && len));
  mark->offered=offered;
  return SSL_CLIENT_HELLO_SUCCESS;
}

static void messages(int write_p, int version, int content_type,
                     const void *buf, size_t len, SSL *ssl, void *argument){
    (void)version;
    (void)argument;
    if(!write_p || content_type!=SSL3_RT_HANDSHAKE || len<4) return;
    struct observed_messages *mark=SSL_get_app_data(ssl);
    MUST(mark);
    mark->count[((const unsigned char *)buf)[0]]++;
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
    MUST(X509_gmtime_adj(X509_getm_notBefore(x),-60));
    MUST(X509_gmtime_adj(X509_getm_notAfter(x),3600));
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
static void series(int chain){
    SSL_CTX *ctx[3]={SSL_CTX_new(TLS_client_method()),SSL_CTX_new(TLS_server_method()),
                     SSL_CTX_new(TLS_server_method())};
    EVP_PKEY *k[3];
    for(int i=0;i<3;i++){
        SSL_CTX *x=ctx[i]; MUST(x);
        MUST(SSL_CTX_set_min_proto_version(x,TLS1_3_VERSION));
        MUST(SSL_CTX_set_max_proto_version(x,TLS1_3_VERSION));
        MUST(SSL_CTX_set1_groups_list(x,"X25519MLKEM768"));
        MUST(SSL_CTX_set1_sigalgs_list(x,"mldsa65"));
        MUST(SSL_CTX_set_ciphersuites(x,"TLS_AES_256_GCM_SHA384"));
        SSL_CTX_clear_options(x,SSL_OP_ALLOW_NO_DHE_KEX);
        MUST(SSL_CTX_set_max_early_data(x,0));
        k[i]=EVP_PKEY_Q_keygen(NULL,NULL,"ML-DSA-65");
        MUST(k[i]);
    }
    X509 *root=issue("test root",1,k[0],NULL,k[0],1);
    X509 *inter=issue("test CA",2,k[1],root,k[0],1);
    X509 *leaf=chain?issue(host,3,k[2],inter,k[1],0):make_leaf(k[2]);
    MUST(X509_STORE_add_cert(SSL_CTX_get_cert_store(ctx[0]),chain?root:leaf));
    fprintf(stderr,"chain %d DER leaf %d intermediate %d\n",chain,i2d_X509(leaf,NULL),chain ? i2d_X509(inter,NULL) : 0);
    SSL_CTX_set_verify(ctx[0],SSL_VERIFY_PEER,NULL);
    for(int j=1;j<=2;j++){
        MUST(SSL_CTX_set_num_tickets(ctx[j],1));
        SSL_CTX_set_client_hello_cb(ctx[j], observe_psk, NULL);
        MUST(SSL_CTX_use_certificate(ctx[j],leaf) && SSL_CTX_use_PrivateKey(ctx[j],k[2]));
        MUST(SSL_CTX_check_private_key(ctx[j]));
        if(chain) MUST(SSL_CTX_add1_chain_cert(ctx[j],inter));
    }
    SSL_SESSION *ticket=NULL;
    const char *mode[4]={"full","resumed","declined","resumed"};
    for(int i=0;i<44;i++){
        // Each four: fresh on A, resume on A, offer A ticket to B, resume on B.
        int phase=i%4;
        SSL *c=SSL_new(ctx[0]),*s=SSL_new(ctx[1+phase/2]);
        MUST(c && s);
        struct observed_messages sent[2]={0};
        MUST(SSL_set_app_data(c,&sent[0]) && SSL_set_app_data(s,&sent[1]));
        SSL_set_msg_callback(c,messages);
        SSL_set_msg_callback(s,messages);
        SSL_set_bio(c,BIO_new(BIO_s_mem()),BIO_new(BIO_s_mem()));
        SSL_set_bio(s,BIO_new(BIO_s_mem()),BIO_new(BIO_s_mem()));
        MUST(SSL_set_tlsext_host_name(c,host));
        MUST(SSL_set1_host(c,host));
        SSL_set_connect_state(c); SSL_set_accept_state(s);
        if(phase) MUST(ticket && SSL_SESSION_is_resumable(ticket) && SSL_set_session(c,ticket));
        long up[2]={0,0},down[2]={0,0};
        int pumps=0;
        for(int j=0;j<20 && !(SSL_is_init_finished(c)&&SSL_is_init_finished(s));j++){
            MUST(j<2);
            step(c);up[j]=pump(c,s);
            step(s);down[j]=pump(s,c);
            MUST(sent[0].count[SSL3_MT_CLIENT_HELLO]==1);
            MUST(sent[0].count[SSL3_MT_FINISHED]==(unsigned)j);
            MUST(sent[1].count[SSL3_MT_FINISHED]==1);
            MUST(sent[1].count[SSL3_MT_NEWSESSION_TICKET]==(unsigned)j);
            MUST(sent[1].count[SSL3_MT_CERTIFICATE]==(unsigned)(!(phase%2)));
            MUST(sent[1].count[SSL3_MT_CERTIFICATE_VERIFY]==(unsigned)(!(phase%2)));
            pumps++;
        }
        MUST(SSL_is_init_finished(c) && SSL_is_init_finished(s));
        MUST(SSL_get_verify_result(c)==X509_V_OK);
        MUST(sent[1].offered==(phase!=0));
        MUST(SSL_version(c)==TLS1_3_VERSION && X509_cmp(SSL_get0_peer_certificate(c),leaf)==0);
        MUST(SSL_session_reused(c)==phase%2 && SSL_session_reused(s)==phase%2);
        MUST(SSL_get0_group_name(c) && !strcmp(SSL_get0_group_name(c),"X25519MLKEM768"));
        if(!(phase%2)) MUST(sk_X509_num(SSL_get0_verified_chain(c))==(chain?3:1));
        unsigned char tmp[1];
        int rc=SSL_read(c,tmp,sizeof tmp);
        MUST(rc<=0 && SSL_get_error(c,rc)==SSL_ERROR_WANT_READ);
        SSL_SESSION_free(ticket);
        ticket=SSL_get1_session(c);
        MUST(ticket && SSL_SESSION_is_resumable(ticket));
        MUST(pumps==2);
        MUST(up[0]>0 && down[0]>0 && up[1]>0 && down[1]>0);
        printf("%s,%s,%ld,%ld,%ld,%ld\n",chain?"chain":"direct",mode[phase],up[0],down[0],up[1],down[1]);
        MUST(SSL_shutdown(c)>=0);pump(c,s);
        MUST(SSL_shutdown(s)>=0);pump(s,c);
        MUST(SSL_shutdown(c)==1);
        SSL_free(c); SSL_free(s);
    }
    SSL_SESSION_free(ticket);
    X509_free(leaf);X509_free(inter);X509_free(root);
    for(int i=0;i<3;i++){SSL_CTX_free(ctx[i]); EVP_PKEY_free(k[i]);}
}
int main(void){
    fprintf(stderr,"%s\n",OpenSSL_version(OPENSSL_VERSION));
    puts("trust,mode,client_hello,server_handshake,client_finished,server_ticket");
    series(0);series(1);
    return 0;
}
