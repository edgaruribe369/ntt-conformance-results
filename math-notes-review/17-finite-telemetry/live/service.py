"""POSIX local restore laboratory. Run with a new directory; no public listener."""
from contextlib import closing,contextmanager,ExitStack
import csv
import multiprocessing as mp
import os
from pathlib import Path
import platform
import socket
import sqlite3
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns as now
from struct import Struct
from protocol import (CASES,SLOTS,ROUNDS,COLS,ACKCOLS,HEADER,BLOCKS,BATCH,L,R,
                      analyze,changes,report,replay,decode,size,schedule)

CTX=mp.get_context('spawn')
ID=Struct('>BBH')
REPLY=Struct('>QQB')
LENGTH=Struct('>I')


def recv_exact(conn,n):
    parts=[]
    while n:
        part=conn.recv(n)
        if not part:
            raise EOFError('worker stopped')
        parts.append(part)
        n-=len(part)
    return b''.join(parts)


def send(conn,data):
    conn.sendall(LENGTH.pack(len(data))+data)


def receive(conn):
    n=LENGTH.unpack(recv_exact(conn,4))[0]
    if n>70000:
        raise ValueError('record too large')
    return recv_exact(conn,n)


@contextmanager
def worker(target,*args):
    left,right=socket.socketpair()
    left.settimeout(90)
    p=CTX.Process(target=target,args=(right,*args))
    try:
        p.start()
        right.close()
        assert receive(left)==b'ready'
        yield left
        send(left,b'')
        p.join(30)
        if p.exitcode!=0:
            raise RuntimeError(f'{target.__name__} exit {p.exitcode}')
    finally:
        left.close()
        right.close()
        if p.pid is not None and p.is_alive():
            p.terminate()
            p.join()


def build(channel,dbfile):
    """Create fresh wrapped data keys, rewrap to a fresh destination, then exit."""
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.hazmat.primitives.keywrap import aes_key_wrap,aes_key_unwrap
    old=os.urandom(32)
    dest=os.urandom(32)
    with closing(sqlite3.connect(dbfile)) as db:
        db.execute('create table records (id blob primary key, wrapped blob, nonce blob, payload blob)')
        with db:
            for t in range(ROUNDS):
                for i,limits in enumerate(CASES.values()):
                    for slot in range(SLOTS):
                        name=ID.pack(t,i,slot)
                        key=os.urandom(32)
                        nonce=os.urandom(12)
                        version=2 if slot%L<limits[slot//L] else 1
                        plain=name+bytes([version])+bytes([slot%251])*(size(slot)-5)
                        data=AESGCM(key).encrypt(nonce,plain,name)
                        envelope=aes_key_wrap(old,key)
                        wrapped=aes_key_wrap(dest,aes_key_unwrap(old,envelope))
                        db.execute('insert into records values(?,?,?,?)',(name,wrapped,nonce,data))
    send(channel,b'ready')
    send(channel,dest)
    assert receive(channel)==b''


def validate(channel):
    """A key-free process compares the recovered application record with generation 2."""
    send(channel,b'ready')
    while request:=receive(channel):
        start=now()
        name,plain=request[:4],request[4:]
        slot=ID.unpack(name)[2]
        if (len(plain)!=size(slot) or name!=plain[:4] or plain[4] not in (1,2) or
            plain[5:]!=bytes([slot%251])*(size(slot)-5)):
            raise ValueError('synthetic record failed structural validation')
        accepted=plain[4]==2
        send(channel,REPLY.pack(0,now()-start,accepted))


def restore(channel,path):
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.hazmat.primitives.keywrap import aes_key_unwrap
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db, worker(validate) as app:
        send(channel,b'ready')
        dest=receive(channel)
        while name:=receive(channel):
            start=now()
            wrapped,nonce,ciphertext=db.execute(
                'select wrapped,nonce,payload from records where id=?',(name,)).fetchone()
            key=aes_key_unwrap(dest,wrapped)
            plain=AESGCM(key).decrypt(nonce,ciphertext,name)
            archive_ns=now()-start
            send(app,name+plain)
            _,check_ns,accepted=REPLY.unpack(receive(app))
            send(channel,REPLY.pack(archive_ns,check_ns,accepted))


def collect(channel,path):
    """Journal de-duplicated reports. Rebuild the decision from committed rows."""
    with closing(sqlite3.connect(path)) as db:
        assert db.execute('pragma journal_mode=wal').fetchone()[0]=='wal'
        db.execute('pragma synchronous=full')
        db.execute('create table if not exists events (id blob primary key, msg blob)')
        send(channel,b'ready')
        while packet:=receive(channel):
            if packet[:1]==b'!':
                t,i,total=ID.unpack(packet[1:])
                case=list(CASES)[i]
                packets=[row[0] for row in db.execute('select msg from events order by id')
                         if decode(row[0])[:2]==(t,i)]
                if len(packets)!=3*BLOCKS:
                    send(channel,b'pending')
                else:
                    _,verdicts=replay(packets,total,t,case)
                    send(channel,bytes(verdicts))
                continue
            decode(packet)
            label=packet[:HEADER.size]
            with db:
                row=db.execute('select msg from events where id=?',(label,)).fetchone()
                if row is None:
                    db.execute('insert into events values(?,?)',(label,packet))
                    reply=b'new'
                elif row[0]==packet:
                    reply=b'duplicate'
                else:
                    reply=b'conflict'
            send(channel,reply)


def request(conn,p):
    send(conn,p)
    return receive(conn)


def write_trial(output):
    import cryptography
    if not __debug__ or os.name!='posix':
        raise RuntimeError('use POSIX and enable assertions')
    print(platform.system(),platform.release(),platform.machine(),
          sys.version.split()[0],sqlite3.sqlite_version,cryptography.__version__,flush=True)
    output.mkdir(exist_ok=False)
    with ExitStack() as stack:
        base=Path(stack.enter_context(TemporaryDirectory(dir=output))).resolve()
        path=base/'archive.sqlite'
        journal=base/'journal.sqlite'
        with worker(build,path) as b:
            dest=receive(b)
        server=stack.enter_context(worker(restore,path))
        send(server,dest)
        def writer(name,cols):
            f=stack.enter_context((output/name).open('x',newline=''))
            w=csv.writer(f,lineterminator='\n')
            w.writerow(cols)
            return w
        log=writer('restores.csv',COLS)
        ack=writer('journal.csv',ACKCOLS)
        checks=writer('checks.csv','trial case pending duplicate conflict words packed ranked carry side'.split())
        for t in range(ROUNDS):
            for i,case in enumerate(CASES):
                order=schedule(t,case)
                total=0
                last=None
                for half in range(2):
                    with worker(collect,journal) as collector:
                        if half:
                            dup=request(collector,last)
                            wrong=request(collector,last[:-1]+bytes([last[-1]^1]))
                            assert dup==b'duplicate' and wrong==b'conflict'
                        for k in range(half*BLOCKS//2,(half+1)*BLOCKS//2):
                            group=order[k*BATCH:(k+1)*BATCH]
                            accepted=[]
                            for a,slot in enumerate(group):
                                name=ID.pack(t,i,slot)
                                start=now()
                                read_ns,check_ns,ok=REPLY.unpack(request(server,name))
                                elapsed=now()-start
                                log.writerow([t,case,k*BATCH+a,slot,size(slot),read_ns,check_ns,elapsed,ok])
                                if ok:
                                    accepted.append(slot)
                            total+=len(accepted)
                            for h,x in enumerate(changes(group,accepted)):
                                start=now()
                                last=report(t,case,k,h,x)
                                middle=now()
                                result=request(collector,last)
                                end=now()
                                assert result==b'new'
                                ack.writerow([t,case,k,h,end-middle,middle-start])
                        result=request(collector,b'!'+ID.pack(t,i,total))
                        if not half:
                            pending=result
                            assert pending==b'pending'
                        else:
                            expected=int(min(CASES[case])>=R)
                            assert result==bytes([expected]*5) and total==sum(CASES[case])
                            checks.writerow([t,case,1,1,1,*result])
                            print(t,case,total,list(result),flush=True)
    (output/'cohorts.csv').write_text(analyze(output))


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('usage: python3 -B service.py NEW_DIRECTORY')
    write_trial(Path(sys.argv[1]))
