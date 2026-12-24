/* A single fixed-size, read-only main database. The parent serves the bytes.
 * No file paths, SQL, keys or other input from outside the local fixture.
 */
#include <sqlite3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int q;
static int ok(sqlite3_file *f) { (void)f; return SQLITE_OK; }
static int getsize(sqlite3_file *f, sqlite3_int64 *n) {
    (void)f; *n=128*4096; return SQLITE_OK;
}
static int rd(sqlite3_file *f, void *dst, int n, sqlite3_int64 off) {
    (void)f;
    if(n<=0 || off<0 || off>128*4096-n) return SQLITE_IOERR_READ;
    printf("R %d %lld %d\n",q,(long long)off,n);
    fflush(stdout);
    if(fread(dst,1,(size_t)n,stdin)!=(size_t)n) {
        memset(dst,0,(size_t)n); return SQLITE_IOERR_SHORT_READ;
    }
    return SQLITE_OK;
}
static int deny(sqlite3_file *f,const void *s,int a,sqlite3_int64 b){
    (void)f;(void)s;(void)a;(void)b;return SQLITE_READONLY;
}
static int trunc_denied(sqlite3_file *f,sqlite3_int64 b){
    (void)f;(void)b;return SQLITE_READONLY;
}
static int noop(sqlite3_file *f,int i){(void)f;(void)i;return SQLITE_OK;}
static int check(sqlite3_file *f,int *p){(void)f;*p=0;return SQLITE_OK;}
static int control(sqlite3_file *f,int op,void *arg){
    (void)f;(void)op;(void)arg;return SQLITE_NOTFOUND;
}
static int sector(sqlite3_file *f){(void)f;return 4096;}
static int characteristics(sqlite3_file *f){(void)f;return SQLITE_IOCAP_IMMUTABLE;}
static const sqlite3_io_methods reader = {
    .iVersion=1, .xClose=ok, .xRead=rd, .xWrite=deny, .xTruncate=trunc_denied,
    .xSync=noop, .xFileSize=getsize, .xLock=noop, .xUnlock=noop,
    .xCheckReservedLock=check, .xFileControl=control, .xSectorSize=sector,
    .xDeviceCharacteristics=characteristics
};
static int opendb(sqlite3_vfs *v,const char *name,sqlite3_file *f,int flags,int *out){
    (void)v; (void)name;
    f->pMethods=NULL;
    if(!(flags&SQLITE_OPEN_MAIN_DB) || !(flags&SQLITE_OPEN_READONLY)) return SQLITE_CANTOPEN;
    f->pMethods=&reader;
    if(out) *out=SQLITE_OPEN_READONLY;
    return SQLITE_OK;
}
static int nofile(sqlite3_vfs *v,const char *s,int flags,int *p){
    (void)v;(void)s;(void)flags;*p=0;return SQLITE_OK;
}
static int fail_delete(sqlite3_vfs *v,const char *s,int flags){
    (void)v;(void)s;(void)flags;return SQLITE_READONLY;
}
static int path(sqlite3_vfs *v,const char *s,int n,char *out){
    (void)v;if(strlen(s)>=(size_t)n)return SQLITE_CANTOPEN;
    memcpy(out,s,strlen(s)+1);return SQLITE_OK;
}
static const char *queries[]={
  "SELECT count(*),sum(plain),sum(ordered) FROM loss WHERE rowid BETWEEN ?1 AND ?2",
  "SELECT count(*),sum(records),sum(helpers) FROM proofs WHERE rowid BETWEEN ?1 AND ?2",
  "SELECT count(*),sum(low),sum(high) FROM approvals WHERE rowid BETWEEN ?1 AND ?2"
};
int main(void){
    sqlite3_vfs v = *sqlite3_vfs_find(NULL);
    v.zName="receipt_lab";v.szOsFile=sizeof(sqlite3_file);
    v.xOpen=opendb;v.xFullPathname=path;v.xDelete=fail_delete;v.xAccess=nofile;
    if(sqlite3_vfs_register(&v,0)!=SQLITE_OK)return 2;
    printf("V %s\n",sqlite3_libversion());
    for(q=0;q<384;++q){
        sqlite3 *db=NULL;
        sqlite3_stmt *s=NULL;
        int job=q/128, i=q%128;
        const int rows[3]={20475,3591,960};
        int len=1+((i*97+37)%481);
        int lo=1+((i*7919+51)%(rows[job]+1-len));
        if(sqlite3_open_v2("fixture.db",&db,SQLITE_OPEN_READONLY,v.zName)!=SQLITE_OK
          || sqlite3_prepare_v2(db,queries[job],-1,&s,NULL)!=SQLITE_OK
          || sqlite3_bind_int(s,1,lo)!=SQLITE_OK || sqlite3_bind_int(s,2,lo+len-1)!=SQLITE_OK
          || sqlite3_step(s)!=SQLITE_ROW){
            fprintf(stderr,"query %d: %s\n",q,sqlite3_errmsg(db));return 3;
        }
        printf("A %d %d %d %d %lld %lld\n",q,lo,len,sqlite3_column_int(s,0),
               (long long)sqlite3_column_int64(s,1),(long long)sqlite3_column_int64(s,2));
        if(sqlite3_step(s)!=SQLITE_DONE || sqlite3_finalize(s)!=SQLITE_OK ||
           sqlite3_close(db)!=SQLITE_OK)return 4;
    }
    return sqlite3_vfs_unregister(&v);
}
