/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 Edgar Uribe
 * Offline X.509 v2 complete and delta CRLs. No private key export. Optional public DER stream for local checks.
 * Optional argv[1] is a two-column schedule of new permanent revocations.
 */
#include <openssl/err.h>
#include <openssl/x509v3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(e) do { if (!(e)) { fprintf(stderr,"line %d: %s\n",__LINE__,#e); \
    ERR_print_errors_fp(stderr); exit(1); } } while (0)
enum { FIRST=120, NOW=256, MAX_IDS=100000 };
#ifdef PUBLIC_STREAM
static void framed(const unsigned char *data,int length) {
    CHECK(length>0 && printf("%d\n",length)>0);
    CHECK(fwrite(data,1,(size_t)length,stdout)==(size_t)length);
}
#endif
static int total, cumulative[NOW+1], when[MAX_IDS+3];
static unsigned long checked, combos;

static void schedule(const char *path) {
    FILE *f=NULL;
    if (path) {
        f=fopen(path,"r"); CHECK(f);
        char header[64];
        CHECK(fgets(header,sizeof header,f));
        CHECK(strcspn(header,"\r\n")==strlen("number,new_revocations") &&
              !strncmp(header,"number,new_revocations",strlen("number,new_revocations")));
    }
    for (int t=FIRST;t<=NOW;t++) {
        int n=t==FIRST?512:1;
        if (f) {
            int epoch;
            CHECK(fscanf(f,"%9d,%9d",&epoch,&n)==2 && epoch==t);
        }
        CHECK(n>=0 && n<=MAX_IDS-total);
        for (int k=0;k<n;k++) when[++total]=t;
        cumulative[t]=total;
    }
    if (f) {
        char extra;
        CHECK(fscanf(f," %c",&extra)==EOF && !ferror(f));
        CHECK(!fclose(f));
    }
    when[total+1]=150;
    when[total+2]=220;
}

static ASN1_TIME *stamp(int number,int days) {
    /* 2026-01-01 00:00 UTC + one minute per model step. */
    ASN1_TIME *t=ASN1_TIME_set(NULL,(time_t)1767225600+(number-FIRST)*60+days*86400);
    CHECK(t && ASN1_STRING_type(t)==V_ASN1_UTCTIME);
    return t;
}

static ASN1_INTEGER *serial(int id) {
    unsigned char bytes[16]={1};
    for (int k=0;k<4;k++) bytes[15-k]=(unsigned char)((unsigned)id>>(8*k));
    ASN1_INTEGER *sn=ASN1_INTEGER_new();
    CHECK(sn && ASN1_STRING_set(sn,bytes,sizeof bytes));
    return sn;
}

static void add_entry(X509_CRL *crl,int id,int event,int reason) {
    X509_REVOKED *rev=X509_REVOKED_new();
    ASN1_INTEGER *sn=serial(id);
    ASN1_TIME *date=stamp(event,0);
    ASN1_ENUMERATED *code=ASN1_ENUMERATED_new();
    CHECK(rev && code && ASN1_ENUMERATED_set(code,reason));
    CHECK(X509_REVOKED_set_serialNumber(rev,sn));
    CHECK(X509_REVOKED_set_revocationDate(rev,date));
    CHECK(X509_REVOKED_add1_ext_i2d(rev,NID_crl_reason,code,0,0));
    CHECK(X509_CRL_add0_revoked(crl,rev));
    ASN1_INTEGER_free(sn); ASN1_TIME_free(date); ASN1_ENUMERATED_free(code);
}

static void number_ext(X509_CRL *crl,int nid,int value,int critical) {
    ASN1_INTEGER *n=ASN1_INTEGER_new();
    CHECK(n && ASN1_INTEGER_set(n,value));
    CHECK(X509_CRL_add1_ext_i2d(crl,nid,n,critical,0));
    ASN1_INTEGER_free(n);
}

static void check_number(X509_CRL *crl,int nid,int expected,int critical) {
    int flag=-1;
    ASN1_INTEGER *n=X509_CRL_get_ext_d2i(crl,nid,&flag,NULL);
    CHECK(n && flag==critical && ASN1_INTEGER_get(n)==expected);
    ASN1_INTEGER_free(n);
}

static int release(int id) {
    CHECK(id==total+1 || id==total+2);
    return when[id]+20;
}

static void inspect_entries(X509_CRL *crl,int number,int base,unsigned char *map,
                            int *count,int *removed) {
    STACK_OF(X509_REVOKED) *list=X509_CRL_get_REVOKED(crl);
    *count=list?sk_X509_REVOKED_num(list):0;
    *removed=0;
    for (int j=0;j<*count;j++) {
        X509_REVOKED *r=sk_X509_REVOKED_value(list,j);
        const ASN1_INTEGER *sn=X509_REVOKED_get0_serialNumber(r);
        CHECK(ASN1_STRING_length(sn)==16 && i2d_X509_REVOKED(r,NULL)==49);
        const unsigned char *s=ASN1_STRING_get0_data(sn);
        unsigned id=0;
        for (int k=12;k<16;k++) id=(id<<8)|s[k];
        CHECK(id>0 && id<=(unsigned)total+2 && !map[id]);
        ASN1_INTEGER *expected=serial((int)id);
        CHECK(!ASN1_INTEGER_cmp(sn,expected));
        ASN1_INTEGER_free(expected);
        int crit=-1;
        ASN1_ENUMERATED *code=X509_REVOKED_get_ext_d2i(r,NID_crl_reason,&crit,NULL);
        CHECK(code && crit==0 && X509_REVOKED_get_ext_count(r)==1);
        int ordinary=(int)id<=total;
        int reason=ordinary?CRL_REASON_CESSATION_OF_OPERATION:
            (base?CRL_REASON_REMOVE_FROM_CRL:CRL_REASON_CERTIFICATE_HOLD);
        CHECK(ASN1_ENUMERATED_get(code)==reason);
        int event=(ordinary || !base)?when[id]:release((int)id);
        CHECK(event>base && event<=number);
        ASN1_TIME *date=stamp(event,0);
        CHECK(!ASN1_TIME_compare(X509_REVOKED_get0_revocationDate(r),date));
        map[id]=(unsigned char)reason;
        *removed+=reason==CRL_REASON_REMOVE_FROM_CRL;
        ASN1_TIME_free(date); ASN1_ENUMERATED_free(code);
    }
    for (int id=1;id<=total;id++) CHECK(!!map[id]==(when[id]>base && when[id]<=number));
    for (int id=total+1;id<=total+2;id++)
        CHECK(!!map[id]==(base?base<release(id):(when[id]<=number && number<release(id))));
}

static unsigned char *object(const char *name,EVP_PKEY *key,X509_NAME *issuer,
                             AUTHORITY_KEYID *aki,int number,int base) {
    CHECK(!base || (base>=FIRST && base<number && number==NOW));
    X509_CRL *c=X509_CRL_new();
    ASN1_TIME *now=stamp(number,0), *next=stamp(number,1);
    CHECK(c && X509_CRL_set_version(c,1) && X509_CRL_set_issuer_name(c,issuer));
    CHECK(X509_CRL_set1_lastUpdate(c,now) && X509_CRL_set1_nextUpdate(c,next));
    CHECK(X509_CRL_add1_ext_i2d(c,NID_authority_key_identifier,aki,0,0));
    number_ext(c,NID_crl_number,number,0);
    if (base) number_ext(c,NID_delta_crl,base,1);
    for (int id=cumulative[base]+1;id<=cumulative[number];id++)
        add_entry(c,id,when[id],CRL_REASON_CESSATION_OF_OPERATION);
    for (int id=total+1;id<=total+2;id++) {
        if (base && base<release(id))
            add_entry(c,id,release(id),CRL_REASON_REMOVE_FROM_CRL);
        if (!base && when[id]<=number && number<release(id))
            add_entry(c,id,when[id],CRL_REASON_CERTIFICATE_HOLD);
    }
    CHECK(X509_CRL_sign(c,key,NULL)>0);
    unsigned char *wire=NULL,*again=NULL;
    int len=i2d_X509_CRL(c,&wire);
    CHECK(len>0);
    X509_CRL_free(c);
    const unsigned char *p=wire;
    c=d2i_X509_CRL(NULL,&p,len);
    CHECK(c && p==wire+len && X509_CRL_verify(c,key)==1);
    CHECK(i2d_X509_CRL(c,&again)==len && !memcmp(wire,again,len));
    CHECK(X509_CRL_get_version(c)==1 && !X509_NAME_cmp(issuer,X509_CRL_get_issuer(c)));
    CHECK(!ASN1_TIME_compare(X509_CRL_get0_lastUpdate(c),now));
    CHECK(!ASN1_TIME_compare(X509_CRL_get0_nextUpdate(c),next));
    CHECK(X509_CRL_get_ext_count(c)==2+!!base);
    CHECK(X509_CRL_get_ext_by_NID(c,NID_issuing_distribution_point,-1)==-1);
    check_number(c,NID_crl_number,number,0);
    if (base) check_number(c,NID_delta_crl,base,1);
    else CHECK(X509_CRL_get_ext_by_NID(c,NID_delta_crl,-1)==-1);
    int crit=-1;
    AUTHORITY_KEYID *a=X509_CRL_get_ext_d2i(c,NID_authority_key_identifier,&crit,NULL);
    CHECK(a && a->keyid && !ASN1_OCTET_STRING_cmp(a->keyid,aki->keyid) && crit==0);
    const ASN1_BIT_STRING *sig=NULL;
    const X509_ALGOR *alg=NULL;
    const ASN1_OBJECT *oid=NULL;
    int ptype=0;
    X509_CRL_get0_signature(c,&sig,&alg);
    X509_ALGOR_get0(&oid,&ptype,NULL,alg);
    const char *expected_oid=!strcmp(name,"Ed25519")?"1.3.101.112":
        !strcmp(name,"ML-DSA-44")?"2.16.840.1.101.3.4.3.17":
        !strcmp(name,"ML-DSA-65")?"2.16.840.1.101.3.4.3.18":"2.16.840.1.101.3.4.3.19";
    ASN1_OBJECT *expected=OBJ_txt2obj(expected_oid,1);
    CHECK(expected && ptype==V_ASN1_UNDEF && OBJ_cmp(oid,expected)==0);
    ASN1_OBJECT_free(expected);
    unsigned char *map=calloc((size_t)total+3,1);
    int count,removed;
    CHECK(map);
    inspect_entries(c,number,base,map,&count,&removed);
#ifdef PUBLIC_STREAM
    framed(wire,len);
#else
    printf("%s,%s,%d,%d,%d,%d,%d,%d\n",name,base?"delta":"full",number,base,
           count,removed,len,ASN1_STRING_length(sig));
#endif
    checked++;
    AUTHORITY_KEYID_free(a); X509_CRL_free(c);
    OPENSSL_free(wire); OPENSSL_free(again);
    ASN1_TIME_free(now); ASN1_TIME_free(next);
    return map;
}

static void series(const char *name) {
    EVP_PKEY *key=EVP_PKEY_Q_keygen(NULL,NULL,name);
    X509_NAME *issuer=X509_NAME_new();
    CHECK(key && issuer && X509_NAME_add_entry_by_txt(issuer,"CN",MBSTRING_ASC,
          (const unsigned char *)"Offline CRL Lab",-1,-1,0));
    unsigned char digest[32];
    unsigned int length=0;
    int size=i2d_PUBKEY(key,NULL);
    unsigned char *spki=NULL;
    CHECK(size>0 && i2d_PUBKEY(key,&spki)==size);
    /* Local issuer identifier = first 20 bytes SHA-256 of DER SPKI. */
    CHECK(EVP_Digest(spki,(size_t)size,digest,&length,EVP_sha256(),NULL) && length==32);
#ifdef PUBLIC_STREAM
    framed(spki,size);
#endif
    OPENSSL_free(spki);
    AUTHORITY_KEYID *aki=AUTHORITY_KEYID_new();
    CHECK(aki && (aki->keyid=ASN1_OCTET_STRING_new()) && ASN1_OCTET_STRING_set(aki->keyid,digest,20));
    unsigned char *complete[NOW+1]={0};
    for (int i=FIRST;i<=NOW;i++) complete[i]=object(name,key,issuer,aki,i,0);
    for (int b=FIRST;b<NOW;b++) {
        unsigned char *delta=object(name,key,issuer,aki,NOW,b);
        for (int c=b;c<NOW;c++) {
            for (int id=1;id<=total+2;id++) {
                int x=delta[id]?delta[id]:complete[c][id];
                if (x==CRL_REASON_REMOVE_FROM_CRL) x=0;
                CHECK(x==complete[NOW][id]);
            }
            combos++;
        }
        free(delta);
    }
    for (int i=FIRST;i<=NOW;i++) free(complete[i]);
    EVP_PKEY_free(key); X509_NAME_free(issuer); AUTHORITY_KEYID_free(aki);
}

int main(int argc,char **argv) {
    CHECK(argc<=2);
    schedule(argc==2?argv[1]:NULL);
    fprintf(stderr,"%s\n",OpenSSL_version(OPENSSL_VERSION));
#ifndef PUBLIC_STREAM
    puts("algorithm,kind,number,base,entries,removals,der_bytes,signature_bytes");
#endif
    series("Ed25519"); series("ML-DSA-44"); series("ML-DSA-65"); series("ML-DSA-87");
    fprintf(stderr,"%lu signed CRLs checked, %lu status reconstructions\n",checked,combos);
    return 0;
}
