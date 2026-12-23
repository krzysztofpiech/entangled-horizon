#!/usr/bin/env python3
"""Crash-safe root checkpoints for F8a R2 on a trusted local Linux filesystem."""
import argparse
import contextlib
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import secrets
import signal
import stat
import subprocess
import sys
import tempfile
import time

import verify_topology as vt
from verify_topology import need

HERE = Path(__file__).resolve().parent
BITS_SHA = '3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759'
TARGET = '0.22508'
FORMAT = 'F8A_R2_CHECKPOINT_V1'
FINAL = 'leaves.tsv'
MANIFEST = 'run.json'
TRACE_HEADER = ('F8A_LEAVES_R2\tCOMPLETE\n' + '\t'.join(vt.FIELDS) + '\n').encode()
ROOTS = range(vt.ROOTS)
ENV = dict(os.environ, LC_ALL='C', OMP_NUM_THREADS='1', OMP_DYNAMIC='FALSE',
           OMP_THREAD_LIMIT='1')
STOP = 0


def request_stop(signum, frame):
    global STOP
    STOP = signum


def check_stop():
    if STOP:
        raise InterruptedError('stop requested')


def log(message):
    print(message, flush=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def identity(worker, bits):
    need(digest(bits) == BITS_SHA, 'unexpected input digest')
    return dict(format=FORMAT, worker_sha256=digest(worker), bits_sha256=BITS_SHA,
                source_sha256=digest(HERE/'certify_qh_slab_r2_1.cpp'),
                driver_sha256=digest(Path(__file__)), verifier_sha256=digest(HERE/'verify_topology.py'),
                threshold=TARGET, threshold_hex=vt.TARGET.hex(), grid=[32,64],
                system=platform.system(), machine=platform.machine(),
                libc=list(platform.libc_ver()), python=platform.python_version())


def probe(worker, bits):
    result = subprocess.run([worker,'--preflight',bits,TARGET], env=ENV,
                            capture_output=True, timeout=15)
    expected = f'F8A_R2_WORKER_V1\t{vt.ROOTS}\t{vt.TARGET.hex()}\n'.encode()
    need(result.returncode == 0 and result.stdout == expected,
         'worker preflight failed: '+result.stderr.decode(errors='replace')[:300])


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(',',':'))+'\n').encode('ascii')


def regular(path):
    need(stat.S_ISREG(path.lstat().st_mode), f'not a regular file: {path.name}')
    return path


@contextlib.contextmanager
def directory(path, start=False, writer=True):
    if start:
        path.mkdir(mode=0o700, exist_ok=False)
        parent = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(parent)
        finally:
            os.close(parent)
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        if writer:
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as e:
                raise ValueError('another coordinator holds this directory') from e
        yield fd
    finally:
        os.close(fd)


def publish(path, dirfd, write, verify=None):
    """Same-directory write, sync, validate, then link without replacing any name."""
    temp = path.parent/('.part-'+secrets.token_hex(16))
    with temp.open('xb') as f:
        try:
            write(f)
            f.flush()
            os.fchmod(f.fileno(),0o400)
            os.fsync(f.fileno())
            if verify:
                verify(temp)
            check_stop()
            os.link(temp,path)    # fails on an existing destination, including a symlink
            os.fsync(dirfd)
        finally:
            temp.unlink(missing_ok=True)
    os.fsync(dirfd)


def bind(path, fd, config, start):
    manifest = path/MANIFEST
    if start:
        raw = canonical(dict(config=config, nonce=secrets.token_hex(16)))
        publish(manifest,fd,lambda f:f.write(raw))
    raw = regular(manifest).read_bytes()
    data = json.loads(raw)
    need(isinstance(data,dict) and isinstance(data.get('nonce'),str) and
         re.fullmatch('[a-f0-9]{32}',data['nonce']), 'invalid run manifest')
    need(raw == canonical(dict(config=config,nonce=data['nonce'])),
         'run identity mismatch: check worker, input, code and environment')
    return sha(raw)


def filename(root):
    return f'root-{root:04d}.ckpt'


def envelope(run_id, root, stream):
    prefix = f'{FORMAT}\t{run_id}\t{root}\t'.encode()
    return prefix + sha(prefix+stream).encode() + b'\n' + stream


def validate(root, stream):
    """Validate a single successful worker response, never a global certificate."""
    need(root in ROOTS and stream.endswith(b'\n'), 'invalid or truncated root')
    lines = stream.split(b'\n')
    need(lines[0]==f'F8A_R2_ROOT_V1\t{root}'.encode(), 'wrong root header')
    need(len(lines)>=4 and lines[-2].startswith(b'END_ROOT\t'), 'invalid or truncated root footer')
    levels = [{} for _ in range(vt.MAX_DEPTH+1)]
    counts = [0,0,0]
    best, minimum = None, math.inf
    for raw in lines[1:-2]:
        need(len(raw)<512, 'overlong row')
        fields = raw.decode('ascii').split('\t')
        need(fields[0]==str(root), 'leaf in wrong root')
        method,lb = vt.add_leaf(fields,levels)
        counts[method-1] += 1
        if lb < minimum:
            minimum,best = lb,tuple(fields)
    vt.cover_root(root,levels)
    footer = lines[-2].decode('ascii').split('\t')
    need(len(footer)==5 and footer[0]=='END_ROOT' and
         list(map(vt.uint,footer[1:4]))==counts and vt.number(footer[4])==minimum,
         'root counters/minimum mismatch')
    return vt.Summary(tuple(counts),minimum,best)


def load_root(path, run_id, root):
    raw = regular(path/filename(root)).read_bytes()
    _,sep,stream = raw.partition(b'\n')
    need(sep and raw==envelope(run_id,root,stream),f'root {root}: identity or SHA-256 mismatch')
    try:
        return validate(root,stream),stream
    except ValueError as exc:
        raise ValueError(f'root {root}: {exc}') from exc


def scan(path, run_id):
    """Ignore only private, uncommitted staging names left after a hard crash."""
    names = {p.name for p in path.iterdir()}
    pending = {n for n in names if re.fullmatch(r'\.part-[0-9a-f]{32}',n)}
    unexpected = names - {MANIFEST,FINAL} - pending - {filename(r) for r in ROOTS}
    need(not unexpected, f'unexpected files in state directory: {sorted(unexpected)[:3]}')
    if pending:
        log(f'IGNORED uncommitted temporary files={len(pending)}')
    summaries = {}
    for root in ROOTS:
        check_stop()
        if filename(root) in names:
            summaries[root] = load_root(path,run_id,root)[0]
    return summaries


def totals(done):
    counts = tuple(sum(s.counts[k] for s in done.values()) for k in range(3))
    best = min(done.values(),key=lambda s:(s.minimum,int(s.row[0]))) if done else None
    return vt.Summary(counts, best.minimum if best else math.inf, best.row if best else ())


def describe(done):
    s = totals(done)
    low = f'{s.minimum:.17g}' if done else '-'
    return f'roots={len(done)}/{vt.ROOTS} leaves={sum(s.counts)} stages={s.counts} min_lb={low}'


def schedule(path, dirfd, config, run_id, worker, bits, jobs, roots, done):
    """Bounded process pool. Only the coordinator writes persistent state."""
    queue = iter(roots)
    active = {}
    try:
        while True:
            check_stop()
            while len(active)<jobs:
                root = next(queue,None)
                if root is None:
                    break
                check_stop()
                need(root in ROOTS and root not in done and root not in active, 'invalid schedule')
                out = tempfile.TemporaryFile(dir=path)
                try:
                    proc = subprocess.Popen([worker,'--root',str(root),bits,TARGET],
                                            stdout=out, env=ENV)
                except BaseException:
                    out.close()
                    raise
                active[root] = (proc,out)
                log(f'WORK root={root}')
            if not active:
                return
            finished = [i for i,(p,_) in active.items() if p.poll() is not None]
            if not finished:
                time.sleep(0.01)
            for root in finished:
                proc,out = active[root]
                need(proc.returncode==0,f'root {root} failed with exit {proc.returncode}')
                out.seek(0)
                data = out.read()
                result = validate(root,data)
                need(identity(worker,bits)==config, 'code or input changed while running')
                check_stop()
                packet = envelope(run_id,root,data)
                publish(path/filename(root),dirfd,lambda f:f.write(packet))
                done[root] = result
                out.close()
                del active[root]
                log(f'SAVED root={root} roots={len(done)}/{vt.ROOTS} '
                    f'leaves={sum(result.counts)} root_min={result.minimum:.17g}')
    finally:
        for proc,out in active.values():
            if proc.poll() is None:
                proc.terminate()
        for proc,out in active.values():
            try:
                proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
            out.close()


def assemble(path,run_id,done,emit):
    need(set(done)==set(ROOTS), 'cannot assemble incomplete coverage')
    emit(TRACE_HEADER)
    for root in ROOTS:
        check_stop()
        summary,data = load_root(path,run_id,root)
        need(summary==done[root],f'root {root} changed during assembly')
        emit(data[data.index(b'\n')+1:data.rindex(b'END_ROOT\t')])
    s = totals(done)
    emit(('\t'.join(map(str,('END',sum(s.counts),*s.counts,s.row[8])))+'\n').encode())


def finish(path,dirfd,run_id,done,read_only=False):
    """Revalidate all packets and use the standard R2 verifier before publishing."""
    final = path/FINAL
    def verify(candidate):
        need(vt.inspect(candidate)==totals(done), 'trace summary differs from committed roots')
    if os.path.lexists(final):
        regular(final)
        expected = hashlib.sha256()
        assemble(path,run_id,done,expected.update)
        need(digest(final)==expected.hexdigest(),'existing final trace differs from checkpoints')
        verify(final)
    elif read_only:
        return False
    else:
        publish(final,dirfd,lambda f:assemble(path,run_id,done,f.write),verify)
    log(f'COMPLETE {describe(done)} sha256={digest(final)} file={final}')
    log('Minimum record '+str(dict(zip(vt.FIELDS,totals(done).row))))
    return True


def selection(text):
    try:
        roots = [vt.uint(x) for x in text.split(',')]
    except ValueError as exc:
        raise argparse.ArgumentTypeError('expected comma-separated root indices') from exc
    if len(roots)>=vt.ROOTS or len(set(roots))!=len(roots) or any(i not in ROOTS for i in roots):
        raise argparse.ArgumentTypeError('expected a proper subset of distinct roots 0..2047')
    return roots


def main():
    parser = argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument('action',choices=['start','resume','status'])
    parser.add_argument('state',type=Path)
    parser.add_argument('--worker',type=Path,default=HERE/'certify_qh_slab_r2_1')
    parser.add_argument('--bits',type=Path,default=HERE/'qh_slab_inputs_r2.bits')
    parser.add_argument('--jobs',type=int,default=1)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--roots',type=selection,help='only these roots, for example 0,500,1862')
    group.add_argument('--limit',type=int,help='maximum number of new roots')
    group.add_argument('--all',action='store_true',help='explicitly request every remaining root')
    args=parser.parse_args()
    start, readonly = args.action=='start', args.action=='status'
    if (args.all or args.roots is not None or args.limit is not None)==readonly:
        parser.error('specify --limit, --roots or --all for start/resume only')
    if not 1<=args.jobs<=vt.ROOTS or (args.limit is not None and not 1<=args.limit<vt.ROOTS):
        parser.error('invalid --jobs or --limit')
    path = args.state.absolute()
    need(vt.ROOTS==2048 and vt.TARGET.hex()=='0x1.ccf6be37de93bp-3', 'unexpected verifier constants')
    worker,bits = args.worker.resolve(strict=True),args.bits.resolve(strict=True)
    config = identity(worker,bits)
    if start:
        probe(worker,bits)
    with directory(path,start,not readonly) as fd:
        run_id = bind(path,fd,config,start)
        done = scan(path,run_id)
        log(f'CHECKED run={run_id} {describe(done)}')
        if not readonly and not start:
            probe(worker,bits)
        if os.path.lexists(path/FINAL):
            finish(path,fd,run_id,done,True)
            return 0
        if readonly:
            log('PAUSED or in progress; no verified final trace')
            return 3
        todo = [r for r in (args.roots or ROOTS) if r not in done][:args.limit]
        schedule(path,fd,config,run_id,worker,bits,args.jobs,todo,done)
        check_stop()
        need(config==identity(worker,bits) and bind(path,fd,config,False)==run_id,
             'run configuration changed')
        if len(done)!=vt.ROOTS:
            log('PAUSED '+describe(done))
            return 3
        finish(path,fd,run_id,done)
        return 0


if __name__=='__main__':
    signal.signal(signal.SIGINT,request_stop)
    signal.signal(signal.SIGTERM,request_stop)
    try:
        sys.exit(main())
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        print(f'STOPPED: {exc}',file=sys.stderr,flush=True)
        sys.exit(128+STOP if STOP else 2)
