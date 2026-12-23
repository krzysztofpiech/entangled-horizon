#!/usr/bin/env python3
"""Comprehensive tests for verify_composite.py:
  1. Real-archive integration test: real 1939 frozen R2 checkpoints (0..1938, read-only!)
     + synthetic valid R2.1 checkpoints (1939..2047) -> PASS + JSON provenance + composite trace!
  2. 15 adversarial mutation tests -> ALL 15 MUST FAIL CLOSED!
"""

import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory

R21_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R21_DIR))
import verify_topology as vt
import verify_composite as vc


def make_synthetic_root_packet(run_id: str, root: int, lb_hex: str = None,
                               bad_gap: bool = False, bad_footer: bool = False) -> bytes:
    if lb_hex is None:
        lb_hex = float(0.25).hex()
        m, e = lb_hex.split('p')
        lb_hex = m.rstrip('0').rstrip('.') + 'p' + e
    p0, p1, t0, t1 = vt.root_bounds(root)
    def hx(f):
        s = float(f).hex()
        m, e = s.split('p')
        return m.rstrip('0').rstrip('.') + 'p' + e
    if bad_gap:
        p1_mod = (p0 + p1) / 2
        row = f'{root}\t1\t0\t{hx(p0)}\t{hx(p1_mod)}\t{hx(t0)}\t{hx(t1)}\t1\t{lb_hex}\t0\n'
    else:
        row = f'{root}\t1\t0\t{hx(p0)}\t{hx(p1)}\t{hx(t0)}\t{hx(t1)}\t1\t{lb_hex}\t0\n'
    c1 = 2 if bad_footer else 1
    stream = f'F8A_R2_ROOT_V1\t{root}\n{row}END_ROOT\t{c1}\t0\t0\t{lb_hex}\n'.encode('ascii')
    prefix = f'{vc.FORMAT}\t{run_id}\t{root}\t'.encode('ascii')
    return prefix + hashlib.sha256(prefix + stream).hexdigest().encode('ascii') + b'\n' + stream


def make_manifest(config_overrides=None, nonce='11111111111111111111111111111111'):
    cfg = {
        'bits_sha256': vc.BITS_SHA,
        'driver_sha256': 'a' * 64,
        'format': vc.FORMAT,
        'grid': [32, 64],
        'libc': ['glibc', '2.39'],
        'machine': 'x86_64',
        'python': '3.12.3',
        'source_sha256': 'b' * 64,
        'system': 'Linux',
        'threshold': vc.TARGET_STR,
        'threshold_hex': vc.TARGET_HEX,
        'verifier_sha256': 'c' * 64,
        'worker_sha256': 'd' * 64,
    }
    if config_overrides:
        cfg.update(config_overrides)
    raw = vc.canonical_json({'config': cfg, 'nonce': nonce})
    return raw, hashlib.sha256(raw).hexdigest()


def build_synthetic_pair(base: Path, split: int = 1939):
    dir_a = base / 'state_r2'
    dir_b = base / 'state_r21'
    dir_a.mkdir()
    dir_b.mkdir()
    raw_a, rid_a = make_manifest({'worker_sha256': '1' * 64, 'source_sha256': '2' * 64}, 'a' * 32)
    raw_b, rid_b = make_manifest({'worker_sha256': '3' * 64, 'source_sha256': '4' * 64}, 'b' * 32)
    (dir_a / 'run.json').write_bytes(raw_a)
    (dir_b / 'run.json').write_bytes(raw_b)
    for r in range(0, split):
        (dir_a / vc.ckpt_name(r)).write_bytes(make_synthetic_root_packet(rid_a, r))
    for r in range(split, vt.ROOTS):
        (dir_b / vc.ckpt_name(r)).write_bytes(make_synthetic_root_packet(rid_b, r))
    return dir_a, dir_b, rid_a, rid_b


def main():
    # =========================================================================
    # TEST 1: Real 1939 frozen R2 checkpoints (read-only) + synthetic 109 R2.1
    # =========================================================================
    with TemporaryDirectory() as td_root:
        td_root = Path(td_root)
        real_r2_state = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/home/krzys/f8a_r2_replay/run-01/state')
        if not real_r2_state.is_dir():
            backup = R21_DIR.parent / 'F8a_R2_replay_AG_session01' / 'state_backup_1939of2048.tar.xz'
            if backup.is_file():
                with tarfile.open(backup, 'r:xz') as tf:
                    tf.extractall(td_root, filter='data')
                real_r2_state = td_root / 'state'
        assert real_r2_state.is_dir(), 'Frozen R2 state directory or Session 01 tar.xz backup not found'
        with TemporaryDirectory() as td:
            td = Path(td)
            dir_b = td / 'synth_r21'
            dir_b.mkdir()
            raw_b, rid_b = make_manifest({'worker_sha256': 'e' * 64, 'source_sha256': 'f' * 64}, '9' * 32)
            (dir_b / 'run.json').write_bytes(raw_b)
            for r in range(1939, vt.ROOTS):
                (dir_b / vc.ckpt_name(r)).write_bytes(make_synthetic_root_packet(rid_b, r))
            out_json = td / 'comp.json'
            out_trace = td / 'comp.tsv'
            rep = vc.verify_composite(
                real_r2_state, dir_b, split=1939,
                bits_path=R21_DIR / 'qh_slab_inputs_r2.bits',
                out_json=out_json, out_trace=out_trace,
            )
            assert rep['roots_total'] == 2048
            assert rep['parts']['R2']['leaves_total'] == 173771
            assert rep['parts']['R2']['stages'] == [63025, 110746, 0]
            assert rep['parts']['R2.1']['leaves_total'] == 109
            assert rep['global']['min_part'] == 'R2'
            assert abs(rep['global']['min_lb'] - 0.22508000365354119) < 1e-16
            assert len(rep['per_root_provenance']) == 2048
            assert out_trace.read_bytes().startswith(b'F8A_LEAVES_COMPOSITE_V1\tCOMPLETE\n')
            print(f'[TEST 1 REAL R2 (1939) + SYNTH R2.1 (109)] PASS: total_leaves={rep["global"]["leaves_total"]} min_lb={rep["global"]["min_lb"]:.17g}')

    # =========================================================================
    # TEST 2: Synthetic full 2048 baseline + 15 adversarial mutations!
    # =========================================================================
    mutations = [
        'identical_run_id',
        'bits_sha_mismatch',
        'threshold_hex_mismatch',
        'machine_mismatch',
        'duplicate_root_overlap',
        'missing_root',
        'out_of_range_root_in_A',
        'swapped_root_packet',
        'cross_run_smuggle',
        'corrupt_1_byte_payload',
        'rehashed_geometry_gap',
        'rehashed_lb_eq_target',
        'rehashed_bad_footer',
        'unexpected_foreign_file',
        'uncommitted_part_file',
    ]
    rejected = 0
    for mut in mutations:
        with TemporaryDirectory() as td:
            td = Path(td)
            dir_a, dir_b, rid_a, rid_b = build_synthetic_pair(td, split=1939)
            if mut == 'identical_run_id':
                shutil.copyfile(dir_a / 'run.json', dir_b / 'run.json')
                for r in range(1939, vt.ROOTS):
                    (dir_b / vc.ckpt_name(r)).write_bytes(make_synthetic_root_packet(rid_a, r))
            elif mut == 'bits_sha_mismatch':
                raw, _ = make_manifest({'bits_sha256': '0' * 64}, 'c' * 32)
                (dir_b / 'run.json').write_bytes(raw)
            elif mut == 'threshold_hex_mismatch':
                raw, _ = make_manifest({'threshold_hex': '0x1.ccf6be37de93ap-3'}, 'c' * 32)
                (dir_b / 'run.json').write_bytes(raw)
            elif mut == 'machine_mismatch':
                raw, _ = make_manifest({'machine': 'aarch64'}, 'c' * 32)
                (dir_b / 'run.json').write_bytes(raw)
            elif mut == 'duplicate_root_overlap':
                (dir_b / vc.ckpt_name(1938)).write_bytes(make_synthetic_root_packet(rid_b, 1938))
            elif mut == 'missing_root':
                (dir_b / vc.ckpt_name(1939)).unlink()
            elif mut == 'out_of_range_root_in_A':
                (dir_b / vc.ckpt_name(1939)).unlink()
                (dir_a / vc.ckpt_name(1939)).write_bytes(make_synthetic_root_packet(rid_a, 1939))
            elif mut == 'swapped_root_packet':
                shutil.copyfile(dir_b / vc.ckpt_name(1940), dir_b / vc.ckpt_name(1941))
            elif mut == 'cross_run_smuggle':
                (dir_b / vc.ckpt_name(1940)).write_bytes(make_synthetic_root_packet(rid_a, 1940))
            elif mut == 'corrupt_1_byte_payload':
                p = dir_b / vc.ckpt_name(1946)
                b = bytearray(p.read_bytes())
                b[-3] ^= 1
                p.write_bytes(bytes(b))
            elif mut == 'rehashed_geometry_gap':
                (dir_b / vc.ckpt_name(1946)).write_bytes(make_synthetic_root_packet(rid_b, 1946, bad_gap=True))
            elif mut == 'rehashed_lb_eq_target':
                (dir_b / vc.ckpt_name(1946)).write_bytes(make_synthetic_root_packet(rid_b, 1946, lb_hex=vc.TARGET_HEX))
            elif mut == 'rehashed_bad_footer':
                (dir_b / vc.ckpt_name(1946)).write_bytes(make_synthetic_root_packet(rid_b, 1946, bad_footer=True))
            elif mut == 'unexpected_foreign_file':
                (dir_b / 'stray.log').write_text('oops\n')
            elif mut == 'uncommitted_part_file':
                (dir_b / ('.part-' + '0' * 32)).write_text('partial\n')

            try:
                vc.verify_composite(dir_a, dir_b, split=1939)
                raise AssertionError(f'MUTATION NOT REJECTED: {mut}')
            except (ValueError, OSError):
                rejected += 1

    print(f'[TEST 2 COMPOSITE MUTATIONS] rejected={rejected}/{len(mutations)} PASS')
    assert rejected == len(mutations)
    print('ALL COMPOSITE VERIFIER TESTS PASSED.')


if __name__ == '__main__':
    main()
