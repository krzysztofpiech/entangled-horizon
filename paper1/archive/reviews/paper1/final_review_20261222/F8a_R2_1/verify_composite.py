#!/usr/bin/env python3
"""Independent fail-closed verifier for the composite F8a R2 + R2.1 certificate.

Verifies two separate, unmodified checkpoint state directories:
  - Part A (frozen R2):   roots 0 .. split-1   (default: 0..1938, 1939 roots)
  - Part B (frozen R2.1): roots split .. 2047  (default: 1939..2047, 109 roots)

Guarantees checked (fail-closed):
  1. Separate canonical run.json manifests and distinct run_ids (never rewritten/merged).
  2. Identical domain, grid [32, 64], input bits SHA-256, decimal/hex threshold, system/machine.
  3. Exact disjoint union covering all 2048 roots (no missing, duplicate, or out-of-range roots;
     no unexpected files or symlinks in either state directory).
  4. Per-root SHA-256 envelope binding to its owning part's run_id and root index.
  5. Exact binary64/rational (fractions.Fraction) coverage of every root rectangle, canonical
     formatting, valid (method, cutoff), TARGET < lb <= 0.5, and END_ROOT counters/minimum.
  6. Per-root provenance recording (part, run_id, worker_sha256, source_sha256, ckpt_sha256).

Note: Topology and manifest verification do NOT independently recompute numerical Fock/BBP
bounds for individual leaves; independent Arb verification of tightest leaves is separate.
"""

import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import re
import stat
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify_topology as vt
from verify_topology import need

BITS_SHA = '3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759'
FORMAT = 'F8A_R2_CHECKPOINT_V1'
TARGET_STR = '0.22508'
TARGET_HEX = '0x1.ccf6be37de93bp-3'
MANIFEST = 'run.json'
REQUIRED_CONFIG_KEYS = {
    'format', 'worker_sha256', 'bits_sha256', 'source_sha256',
    'driver_sha256', 'verifier_sha256', 'threshold', 'threshold_hex',
    'grid', 'system', 'machine', 'libc', 'python',
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def ensure_regular(path: Path) -> Path:
    need(stat.S_ISREG(path.lstat().st_mode), f'not a regular file: {path}')
    return path


def canonical_json(obj) -> bytes:
    return (json.dumps(obj, sort_keys=True, separators=(',', ':')) + '\n').encode('ascii')


def ckpt_name(root: int) -> str:
    return f'root-{root:04d}.ckpt'


def load_manifest(state_dir: Path, label: str, expected_hashes: dict):
    need(stat.S_ISDIR(state_dir.lstat().st_mode), f'{label}: state path is not a directory')
    mpath = ensure_regular(state_dir / MANIFEST)
    raw = mpath.read_bytes()
    data = json.loads(raw.decode('ascii'))
    need(isinstance(data, dict) and set(data.keys()) == {'config', 'nonce'},
         f'{label}: invalid run.json top-level keys')
    nonce = data['nonce']
    need(isinstance(nonce, str) and re.fullmatch(r'[a-f0-9]{32}', nonce),
         f'{label}: invalid nonce')
    cfg = data['config']
    need(isinstance(cfg, dict) and set(cfg.keys()) == REQUIRED_CONFIG_KEYS,
         f'{label}: invalid config keys')
    need(raw == canonical_json(data), f'{label}: noncanonical run.json encoding')

    # Verify mathematical/domain contract
    need(cfg['format'] == FORMAT, f'{label}: wrong format {cfg["format"]}')
    need(cfg['bits_sha256'] == BITS_SHA, f'{label}: unexpected bits_sha256 {cfg["bits_sha256"]}')
    need(cfg['threshold'] == TARGET_STR, f'{label}: unexpected threshold {cfg["threshold"]}')
    need(cfg['threshold_hex'] == TARGET_HEX, f'{label}: unexpected threshold_hex {cfg["threshold_hex"]}')
    need(cfg['grid'] == [32, 64], f'{label}: unexpected grid {cfg["grid"]}')
    for hkey in ('worker_sha256', 'bits_sha256', 'source_sha256', 'driver_sha256', 'verifier_sha256'):
        need(isinstance(cfg[hkey], str) and re.fullmatch(r'[a-f0-9]{64}', cfg[hkey]),
             f'{label}: invalid hex sha256 for {hkey}')
    for key, exp in expected_hashes.items():
        if exp is not None:
            need(cfg[key] == exp, f'{label}: {key} mismatch (got {cfg[key]}, expected {exp})')

    run_id = sha256_bytes(raw)
    return run_id, cfg


def scan_state_dir(state_dir: Path, label: str, allow_part: bool):
    """Strictly enumerate root checkpoint files; reject any foreign file or symlink."""
    found_roots = set()
    ignored_parts = 0
    for p in state_dir.iterdir():
        name = p.name
        if name == MANIFEST:
            ensure_regular(p)
            continue
        if re.fullmatch(r'\.part-[0-9a-f]{32}', name):
            need(allow_part, f'{label}: uncommitted staging file present: {name}')
            ignored_parts += 1
            continue
        m = re.fullmatch(r'root-([0-9]{4})\.ckpt', name)
        need(m is not None, f'{label}: unexpected file in state directory: {name}')
        ensure_regular(p)
        r = int(m.group(1))
        need(0 <= r < vt.ROOTS, f'{label}: root index out of range: {name}')
        found_roots.add(r)
    return found_roots, ignored_parts


def verify_root_packet(state_dir: Path, run_id: str, root: int, label: str):
    path = ensure_regular(state_dir / ckpt_name(root))
    raw = path.read_bytes()
    ckpt_hash = sha256_bytes(raw)
    hdr, sep, stream = raw.partition(b'\n')
    prefix = f'{FORMAT}\t{run_id}\t{root}\t'.encode('ascii')
    expected_hdr = prefix + sha256_bytes(prefix + stream).encode('ascii')
    need(sep and hdr == expected_hdr, f'{label} root {root}: envelope run_id/index/SHA-256 mismatch')

    need(stream.endswith(b'\n'), f'{label} root {root}: truncated stream')
    lines = stream.split(b'\n')
    need(lines[-1] == b'', f'{label} root {root}: malformed trailing newline')
    need(lines[0] == f'F8A_R2_ROOT_V1\t{root}'.encode('ascii'), f'{label} root {root}: wrong root header')
    need(len(lines) >= 4 and lines[-2].startswith(b'END_ROOT\t'), f'{label} root {root}: missing END_ROOT footer')

    levels = [{} for _ in range(vt.MAX_DEPTH + 1)]
    counts = [0, 0, 0]
    best, minimum = None, math.inf
    leaf_lines = lines[1:-2]
    for raw_row in leaf_lines:
        need(len(raw_row) < 512, f'{label} root {root}: overlong row')
        fields = raw_row.decode('ascii').split('\t')
        need(fields[0] == str(root), f'{label} root {root}: leaf has wrong root id {fields[0]}')
        method, lb = vt.add_leaf(fields, levels)
        counts[method - 1] += 1
        if lb < minimum:
            minimum, best = lb, tuple(fields)

    vt.cover_root(root, levels)
    footer = lines[-2].decode('ascii').split('\t')
    need(len(footer) == 5 and footer[0] == 'END_ROOT' and
         list(map(vt.uint, footer[1:4])) == counts and vt.number(footer[4]) == minimum,
         f'{label} root {root}: END_ROOT counters or minimum mismatch')

    return vt.Summary(tuple(counts), minimum, best), ckpt_hash, leaf_lines


def verify_composite(state_r2: Path, state_r21: Path, split: int = 1939,
                     bits_path: Path = None,
                     expect_r2: dict = None, expect_r21: dict = None,
                     allow_part: bool = False,
                     out_json: Path = None, out_trace: Path = None):
    need(vt.ROOTS == 2048 and vt.TARGET.hex() == TARGET_HEX and F(vt.TARGET) > F(TARGET_STR),
         'verifier constants mismatch')
    need(1 <= split < vt.ROOTS, f'split must be in [1, {vt.ROOTS - 1}]')
    if bits_path is not None:
        need(sha256_file(bits_path) == BITS_SHA, 'bits file SHA-256 mismatch')

    run_id_a, cfg_a = load_manifest(state_r2, 'R2', expect_r2 or {})
    run_id_b, cfg_b = load_manifest(state_r21, 'R2.1', expect_r21 or {})
    need(run_id_a != run_id_b, 'R2 and R2.1 manifests have identical run_id')

    # Cross-check shared platform & mathematical contract
    for shared_key in ('format', 'bits_sha256', 'threshold', 'threshold_hex', 'grid', 'system', 'machine'):
        need(cfg_a[shared_key] == cfg_b[shared_key],
             f'shared contract mismatch on {shared_key}: R2={cfg_a[shared_key]} vs R2.1={cfg_b[shared_key]}')

    roots_a, parts_a = scan_state_dir(state_r2, 'R2', allow_part)
    roots_b, parts_b = scan_state_dir(state_r21, 'R2.1', allow_part)

    expected_a = set(range(0, split))
    expected_b = set(range(split, vt.ROOTS))
    overlap = roots_a & roots_b
    need(not overlap, f'duplicate roots present in both states: {sorted(overlap)[:10]}')
    need(roots_a == expected_a,
         f'R2 root set mismatch: count={len(roots_a)} expected={len(expected_a)} '
         f'missing={sorted(expected_a - roots_a)[:5]} extra={sorted(roots_a - expected_a)[:5]}')
    need(roots_b == expected_b,
         f'R2.1 root set mismatch: count={len(roots_b)} expected={len(expected_b)} '
         f'missing={sorted(expected_b - roots_b)[:5]} extra={sorted(roots_b - expected_b)[:5]}')
    need((roots_a | roots_b) == set(range(vt.ROOTS)), 'incomplete 2048-root union')

    # Verify all 2048 roots in exact order 0..2047
    part_counts = {'R2': [0, 0, 0], 'R2.1': [0, 0, 0]}
    part_min = {'R2': (math.inf, None), 'R2.1': (math.inf, None)}
    global_counts = [0, 0, 0]
    global_min = (math.inf, None, None)  # (lb, row, part)
    per_root_prov = []

    trace_fp = None
    try:
        if out_trace is not None:
            trace_fp = out_trace.open('wb')
            trace_fp.write(b'F8A_LEAVES_COMPOSITE_V1\tCOMPLETE\n')
            trace_fp.write(f'# R2\t0..{split - 1}\trun_id={run_id_a}\tworker_sha256={cfg_a["worker_sha256"]}\tsource_sha256={cfg_a["source_sha256"]}\n'.encode('ascii'))
            trace_fp.write(f'# R2.1\t{split}..{vt.ROOTS - 1}\trun_id={run_id_b}\tworker_sha256={cfg_b["worker_sha256"]}\tsource_sha256={cfg_b["source_sha256"]}\n'.encode('ascii'))
            trace_fp.write(('\t'.join(['part', *vt.FIELDS]) + '\n').encode('ascii'))

        for r in range(vt.ROOTS):
            if r < split:
                label, sdir, rid = 'R2', state_r2, run_id_a
            else:
                label, sdir, rid = 'R2.1', state_r21, run_id_b
            summary, ckpt_hash, leaf_lines = verify_root_packet(sdir, rid, r, label)
            for k in range(3):
                part_counts[label][k] += summary.counts[k]
                global_counts[k] += summary.counts[k]
            if summary.minimum < part_min[label][0]:
                part_min[label] = (summary.minimum, summary.row)
            if summary.minimum < global_min[0]:
                global_min = (summary.minimum, summary.row, label)
            per_root_prov.append({
                'root': r,
                'part': label,
                'run_id': rid,
                'ckpt_sha256': ckpt_hash,
                'leaves': sum(summary.counts),
                'stages': list(summary.counts),
                'root_min': summary.minimum,
                'root_min_hex': summary.row[8],
            })
            if trace_fp is not None:
                prefix_b = (label + '\t').encode('ascii')
                for raw_row in leaf_lines:
                    trace_fp.write(prefix_b + raw_row + b'\n')

        if trace_fp is not None:
            g_tot = sum(global_counts)
            trace_fp.write((
                f'END_COMPOSITE\t{g_tot}\t{global_counts[0]}\t{global_counts[1]}\t{global_counts[2]}\t'
                f'{global_min[1][8]}\t{global_min[2]}\n'
            ).encode('ascii'))
    finally:
        if trace_fp is not None:
            trace_fp.close()

    report = {
        'certificate_type': 'F8A_COMPOSITE_R2_R2_1_V1',
        'roots_total': vt.ROOTS,
        'split_index': split,
        'shared_contract': {
            'format': FORMAT,
            'bits_sha256': BITS_SHA,
            'threshold': TARGET_STR,
            'threshold_hex': TARGET_HEX,
            'grid': [32, 64],
            'system': cfg_a['system'],
            'machine': cfg_a['machine'],
        },
        'parts': {
            'R2': {
                'root_range': [0, split - 1],
                'roots_count': split,
                'run_id': run_id_a,
                'config': cfg_a,
                'ignored_part_files': parts_a,
                'leaves_total': sum(part_counts['R2']),
                'stages': part_counts['R2'],
                'min_lb': part_min['R2'][0],
                'min_record': dict(zip(vt.FIELDS, part_min['R2'][1])),
            },
            'R2.1': {
                'root_range': [split, vt.ROOTS - 1],
                'roots_count': vt.ROOTS - split,
                'run_id': run_id_b,
                'config': cfg_b,
                'ignored_part_files': parts_b,
                'leaves_total': sum(part_counts['R2.1']),
                'stages': part_counts['R2.1'],
                'min_lb': part_min['R2.1'][0],
                'min_record': dict(zip(vt.FIELDS, part_min['R2.1'][1])),
            },
        },
        'global': {
            'leaves_total': sum(global_counts),
            'stages': global_counts,
            'min_lb': global_min[0],
            'min_lb_hex': global_min[1][8],
            'margin_over_machine_target': global_min[0] - vt.TARGET,
            'margin_over_decimal_target': float(F(global_min[0]) - F(TARGET_STR)),
            'min_part': global_min[2],
            'min_record': dict(zip(vt.FIELDS, global_min[1])),
        },
        'per_root_provenance': per_root_prov,
    }
    if out_json is not None:
        out_json.write_text(json.dumps(report, indent=2) + '\n', encoding='ascii')
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('state_r2', type=Path, help='State directory containing frozen R2 roots (0..split-1)')
    p.add_argument('state_r21', type=Path, help='State directory containing R2.1 roots (split..2047)')
    p.add_argument('--split', type=int, default=1939, help='First root index owned by R2.1 (default: 1939)')
    p.add_argument('--bits', type=Path, default=None, help='Optional qh_slab_inputs_r2.bits to verify SHA-256')
    p.add_argument('--r2-worker', type=Path, default=None, help='Optional R2 binary to verify worker_sha256')
    p.add_argument('--r2-source', type=Path, default=None, help='Optional R2 C++ source to verify source_sha256')
    p.add_argument('--r21-worker', type=Path, default=None, help='Optional R2.1 binary to verify worker_sha256')
    p.add_argument('--r21-source', type=Path, default=None, help='Optional R2.1 C++ source to verify source_sha256')
    p.add_argument('--allow-part', action='store_true', help='Allow uncommitted .part-* files in state dirs')
    p.add_argument('--out-json', type=Path, default=None, help='Write composite provenance JSON report')
    p.add_argument('--out-trace', type=Path, default=None, help='Write assembled composite leaf trace TSV')
    args = p.parse_args()

    expect_r2 = {
        'worker_sha256': sha256_file(args.r2_worker) if args.r2_worker else None,
        'source_sha256': sha256_file(args.r2_source) if args.r2_source else None,
    }
    expect_r21 = {
        'worker_sha256': sha256_file(args.r21_worker) if args.r21_worker else None,
        'source_sha256': sha256_file(args.r21_source) if args.r21_source else None,
    }
    try:
        rep = verify_composite(
            args.state_r2, args.state_r21, split=args.split, bits_path=args.bits,
            expect_r2=expect_r2, expect_r21=expect_r21, allow_part=args.allow_part,
            out_json=args.out_json, out_trace=args.out_trace,
        )
    except (ValueError, OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        sys.exit(f'COMPOSITE VERIFY FAIL: {exc}')

    g = rep['global']
    pa, pb = rep['parts']['R2'], rep['parts']['R2.1']
    print(f'COMPOSITE TOPOLOGY PASS: roots=2048 (R2: 0..{args.split-1}, R2.1: {args.split}..2047)')
    print(f'  R2   : run_id={pa["run_id"]} leaves={pa["leaves_total"]} stages={pa["stages"]} min_lb={pa["min_lb"]:.17g}')
    print(f'  R2.1 : run_id={pb["run_id"]} leaves={pb["leaves_total"]} stages={pb["stages"]} min_lb={pb["min_lb"]:.17g}')
    print(f'  TOTAL: leaves={g["leaves_total"]} stages={g["stages"]} min_lb={g["min_lb"]:.17g} '
          f'margin_machine={g["margin_over_machine_target"]:.17g} owner={g["min_part"]}')
    print(f'  Minimum record: {g["min_record"]}')
    print('  NOTE: Numerical leaf bounds NOT independently verified by topology check; '
          'independent Arb verification of tightest leaves required.')


if __name__ == '__main__':
    main()
