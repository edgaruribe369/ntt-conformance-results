/* SPDX-License-Identifier: MIT */
#include <openssl/ssl.h>
#include <openssl/err.h>
#include <openssl/quic.h>
#include <arpa/inet.h>
#include <stdio.h>
#include <stdlib.h>
#define OK(x) do { if (!(x)) {fprintf(stderr, "failure at line %d: %s\n", __LINE__,#x); ERR_print_errors_fp(stderr);exit(1);} } while(0)
static unsigned char proto[]={2,'h','3'};
static int alpn(SSL *s,const unsigned char **out,unsigned char *len,
                const unsigned char *in,unsigned int n,void *arg) {
    (void)s;(void)arg;
    return SSL_select_next_proto((unsigned char **)out,len,proto,3,in,n)==OPENSSL_NPN_NEGOTIATED
        ? SSL_TLSEXT_ERR_OK : SSL_TLSEXT_ERR_ALERT_FATAL;
}
static void msg(int write,int ver,int type,const void *buf,size_t len,SSL *s,void *arg) {
    (void)ver;(void)s;(void)arg;
    if(type==SSL3_RT_HANDSHAKE && write && len)
        printf(" H%d:%zu",((const unsigned char*)buf)[0],len);
}
static BIO_ADDR *addr(int p) {
    BIO_ADDR *a=BIO_ADDR_new();
    struct in_addr ip={htonl(INADDR_LOOPBACK)};
    OK(a && BIO_ADDR_rawmake(a,AF_INET,&ip,sizeof ip,htons(p)));
    return a;
}
static BIO *wire(SSL *s,int peer) {
    BIO *a,*b;
    OK(BIO_new_bio_dgram_pair(&a,0,&b,0));
    OK(BIO_dgram_set_caps(a,15)); OK(BIO_dgram_set_caps(b,15));
    OK(BIO_dgram_set0_local_addr(a,addr(peer==443?3001:443)));
    OK(BIO_dgram_set0_local_addr(b,addr(peer)));
    SSL_set_bio(s,a,a); OK(SSL_set_blocking_mode(s,0)); return b;
}
static void pass(BIO *a,BIO *b,char c) {
    unsigned char d[65536]; int n;
    while((n=BIO_read(a,d,sizeof d))>0) {
        printf(" %c%d:%x",c,n,d[0]>>4);
        if(c=='C' && (d[0]>>4)==12) {
            OK(n>=18 && d[1]==0 && d[2]==0 && d[3]==0 && d[4]==1);
            OK(d[5]==8 && d[14]==0 && (d[15]==0 || d[15]==60));
            printf(":%d",d[15]);
        }
        OK(BIO_write(b,d,n)==n);
    }
    OK(BIO_should_retry(a));
}
static void advance(SSL *s) {
    int r=SSL_do_handshake(s);
    if(r!=1) {
        int e=SSL_get_error(s,r);
        OK(e==SSL_ERROR_WANT_READ || e==SSL_ERROR_WANT_WRITE);
    }
}
int main(int argc,char **argv) {
    OK(argc==6);
    SSL_CTX *cc=SSL_CTX_new(OSSL_QUIC_client_method()),*sc=SSL_CTX_new(OSSL_QUIC_server_method());
    OK(cc && sc);
    OK(SSL_CTX_use_certificate_chain_file(sc,argv[1]));
    OK(SSL_CTX_use_PrivateKey_file(sc,argv[2],SSL_FILETYPE_PEM));
    OK(SSL_CTX_load_verify_locations(cc,argv[1],NULL));
    SSL_CTX_set_verify(cc,SSL_VERIFY_PEER,NULL);
    OK(SSL_CTX_set1_groups_list(cc,argv[3]));
    OK(SSL_CTX_set1_groups_list(sc,argv[5]));
    SSL_CTX_set_alpn_select_cb(sc,alpn,NULL);
    SSL_CTX_set_msg_callback(cc,msg); SSL_CTX_set_msg_callback(sc,msg);
    SSL *c=SSL_new(cc),*l=SSL_new_listener(sc,0),*s=NULL;
    OK(c && l); BIO *a=wire(c,443),*b=wire(l,3001);
    BIO_ADDR *peer=addr(443); OK(SSL_set1_initial_peer_addr(c,peer)); BIO_ADDR_free(peer);
    OK(SSL_set_tlsext_host_name(c,argv[4]));OK(SSL_set1_host(c,argv[4]));
    OK(SSL_set_alpn_protos(c,proto,3)==0); SSL_set_connect_state(c); OK(SSL_listen(l));
    for(int k=0;k<100;k++) {
        advance(c);pass(a,b,'C');
        OK(SSL_handle_events(l));
        if(!s && SSL_get_accept_connection_queue_len(l)) {
            s=SSL_accept_connection(l,SSL_ACCEPT_CONNECTION_NO_BLOCK); OK(s);
            OK(SSL_set_blocking_mode(s,0));
        }
        if(s) advance(s);
        pass(b,a,'S');
        if(s && SSL_is_init_finished(s) && SSL_is_init_finished(c)) break;
    }
    OK(s && SSL_is_init_finished(s) && SSL_is_init_finished(c) && SSL_get_verify_result(c)==X509_V_OK);
    const char *group=SSL_get0_group_name(c);
    OK(group!=NULL); printf(" G%s OK\n",group);
    SSL_free(c);SSL_free(s);SSL_free(l);BIO_free(a);BIO_free(b);SSL_CTX_free(cc);SSL_CTX_free(sc);
    return 0;
}
