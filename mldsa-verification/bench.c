/* Edgar Uribe. MIT. Offline verification scheduling, with ephemeral test keys.
 * Each registry index denotes one immutable, already trusted key generation.
 * No cryptographic operation is combined, replaced or skipped.
 */
#define _POSIX_C_SOURCE 200809L
#include <openssl/evp.h>
#include <openssl/err.h>
#include <openssl/x509.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { C=4, K=16, W=6, N=32, JOBS=N*W, KEYS=72, BLOCKS=18 };
enum mode { PARSE, LRU, SORT, SNAKE, PLAN, RESIDENT, MODES };
static const char *modes[]={"parse","lru","sorted","snake","plan","resident"};
enum profile { HOT, STRIPE, SEAM, SHIFT, PROFILES };
static const char *profiles[]={"hot","stripe","seam","shift"};
typedef struct { unsigned char *der; int len; EVP_PKEY *pub; } Key;
typedef struct { int id; unsigned char msg[96], *sig; size_t len; } Job;
typedef struct { int id; EVP_PKEY *p; } Slot;
typedef struct { Slot slot[C]; int count, imports; } Cache;
typedef struct { int n, item[C]; } Set;
static Key registry[KEYS];
static Job jobs[JOBS];
static void check(int ok) {
    if (!ok) { ERR_print_errors_fp(stderr); fputs("benchmark check failed\n",stderr); exit(2); }
}
static uint64_t now(void) {
    struct timespec t;
    check(clock_gettime(CLOCK_MONOTONIC,&t)==0);
    return (uint64_t)t.tv_sec*1000000000ULL+(uint64_t)t.tv_nsec;
}
static EVP_PKEY *decode(int id) {
    const unsigned char *p=registry[id].der;
    EVP_PKEY *v=d2i_PUBKEY(NULL,&p,registry[id].len);
    check(v!=NULL && p==registry[id].der+registry[id].len);
    return v;
}
static void init_registry(const char *name, EVP_PKEY **signers) {
    EVP_PKEY_CTX *ctx=EVP_PKEY_CTX_new_from_name(NULL,name,NULL);
    check(ctx && EVP_PKEY_keygen_init(ctx)>0);
    for (int i=0;i<KEYS;i++) {
        check(EVP_PKEY_generate(ctx,&signers[i])>0);
        registry[i].len=i2d_PUBKEY(signers[i],&registry[i].der);
        check(registry[i].len>0);
        registry[i].pub=decode(i);
    }
    EVP_PKEY_CTX_free(ctx);
}
static int identity(int profile,int w,int j) {
    int k=j%K;
    switch (profile) {
    case HOT: return j%C;
    case STRIPE: return k;
    case SEAM: return k<C ? k : k+(w%2)*(K-C);
    default: {
        int base=(w/3)*36;
        if (w%3==0) return base+k;
        if (w%3==1) return base+(k<8?k:k+8);
        return base+(k<C?k:k+20);
    }}
}
static void prepare(int profile, EVP_PKEY **signers) {
    for (int i=0;i<JOBS;i++) {
        Job *a=&jobs[i];
        a->id=identity(profile,i/N,i%N);
        memset(a->msg,0,sizeof a->msg);
        snprintf((char*)a->msg,sizeof a->msg,"release=%d;object=%d;generation=%d",profile,i,a->id);
        EVP_MD_CTX *ctx=EVP_MD_CTX_new();
        check(ctx && EVP_DigestSignInit_ex(ctx,NULL,NULL,NULL,NULL,signers[a->id],NULL)>0);
        a->len=(size_t)EVP_PKEY_get_size(signers[a->id]);
        a->sig=OPENSSL_malloc(a->len);
        check(a->sig && EVP_DigestSign(ctx,a->sig,&a->len,a->msg,sizeof a->msg)==1);
        EVP_MD_CTX_free(ctx);
    }
}
static int verify(const Job *a, EVP_PKEY *key) {
    EVP_MD_CTX *ctx=EVP_MD_CTX_new();
    check(ctx && EVP_DigestVerifyInit_ex(ctx,NULL,NULL,NULL,NULL,key,NULL)>0);
    int r=EVP_DigestVerify(ctx,a->sig,a->len,a->msg,sizeof a->msg);
    EVP_MD_CTX_free(ctx);
    check(r==0 || r==1);
    return r;
}
static EVP_PKEY *lookup(Cache *cache,int id) {
    int i=0;
    while (i<cache->count && cache->slot[i].id!=id) i++;
    Slot s;
    if (i==cache->count) {
        if (i==C) EVP_PKEY_free(cache->slot[--i].p);
        else cache->count++;
        s=(Slot){id,decode(id)};
        cache->imports++;
    } else s=cache->slot[i];
    memmove(&cache->slot[1],&cache->slot[0],(size_t)i*sizeof s);
    cache->slot[0]=s;
    return s.p;
}
static int has(const Set *s,int k) {
    for (int i=0;i<s->n;i++) if (s->item[i]==k) return 1;
    return 0;
}
/* Pick up to C common keys at each boundary, excluding the next reservation.
 * b[0] and b[W] are empty. No future window is executed before a previous one. */
static void order(int mode,int *permutation) {
    if (mode==PARSE || mode==LRU || mode==RESIDENT) {
        for (int i=0;i<JOBS;i++) permutation[i]=i;
        return;
    }
    int first[W][KEYS], next[JOBS], pos=0;
    Set b[W+1]={0};
    for (int w=0;w<W;w++) {
        for (int k=0;k<KEYS;k++) first[w][k]=-1;
        for (int i=(w+1)*N-1;i>=w*N;i--) {
            int k=jobs[i].id;
            next[i]=first[w][k]; first[w][k]=i;
        }
    }
    if (mode==PLAN)
        for (int w=W-1;w>0;w--)
            for (int k=0;k<KEYS && b[w].n<C;k++)
                if (first[w-1][k]>=0 && first[w][k]>=0 && !has(&b[w+1],k))
                    b[w].item[b[w].n++]=k;
    for (int w=0;w<W;w++) {
        for (int pass=0;pass<(mode==PLAN?3:1);pass++) {
            for (int j=0;j<KEYS;j++) {
                int k=(mode==SNAKE && (w%2))?KEYS-1-j:j;
                if (first[w][k]<0) continue;
                if (mode==PLAN && (has(&b[w],k)?0:has(&b[w+1],k)?2:1)!=pass) continue;
                for (int i=first[w][k];i>=0;i=next[i]) permutation[pos++]=i;
            }
        }
        check(pos==(w+1)*N);
    }
}
static uint64_t run(int mode,int *imports,int *verdicts) {
    int perm[JOBS];
    Cache c={0};
    uint64_t start=now();
    order(mode,perm);
    for (int j=0;j<JOBS;j++) {
        int i=perm[j], k=jobs[i].id;
        EVP_PKEY *p;
        if (mode==PARSE) { p=decode(k); c.imports++; }
        else if (mode==RESIDENT) p=registry[k].pub;
        else p=lookup(&c,k);
        verdicts[i]=verify(&jobs[i],p);
        if (mode==PARSE) EVP_PKEY_free(p);
    }
    for (int i=0;i<c.count;i++) EVP_PKEY_free(c.slot[i].p);
    uint64_t elapsed=now()-start;
    *imports=c.imports;
    return elapsed;
}
/* Same workload, varied verdicts. A changed message and a different
 * generation must both be rejected. Restore originals before timing. */
static void controls(void) {
    int orig=jobs[1].id, v[JOBS], n;
    jobs[0].msg[90]=1;
    jobs[1].id=(orig+1)%KEYS;
    for (int m=0;m<MODES;m++) {
        for (int i=0;i<JOBS;i++) v[i]=-1;
        run(m,&n,v);
        for (int i=0;i<JOBS;i++) check(v[i]==(i>=2));
    }
    jobs[0].msg[90]=0; jobs[1].id=orig; ERR_clear_error();
}
int main(void) {
    const char *names[]={"ML-DSA-44","ML-DSA-65","ML-DSA-87"};
    fprintf(stderr,"%s\n",OpenSSL_version(OPENSSL_VERSION));
    puts("algorithm,profile,block,position,method,jobs,imports,elapsed_ns");
    for (int a=0;a<3;a++) {
        EVP_PKEY *signers[KEYS]={0};
        init_registry(names[a],signers);
        for (int p=0;p<PROFILES;p++) {
            prepare(p,signers);
            controls();
            for (int b=0;b<BLOCKS;b++) {
                /* Balanced Williams order for six methods. */
                const int seq[MODES]={0,1,5,2,4,3};
                for (int pos=0;pos<MODES;pos++) {
                    int m=(seq[pos]+b)%MODES,n,v[JOBS];
                    for (int i=0;i<JOBS;i++) v[i]=-1;
                    uint64_t elapsed=run(m,&n,v);
                    for (int i=0;i<JOBS;i++) check(v[i]==1);
                    printf("%s,%s,%d,%d,%s,%d,%d,%llu\n",names[a],profiles[p],
                           b,pos,modes[m],JOBS,n,(unsigned long long)elapsed);
                }
            }
            for (int i=0;i<JOBS;i++) OPENSSL_free(jobs[i].sig);
            fflush(stdout);
        }
        for (int i=0;i<KEYS;i++) {
            EVP_PKEY_free(signers[i]); EVP_PKEY_free(registry[i].pub);
            OPENSSL_free(registry[i].der); registry[i]=(Key){0};
        }
    }
    return 0;
}
