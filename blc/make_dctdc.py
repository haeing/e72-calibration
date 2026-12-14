#!/usr/bin/env python3
"""Build BLC DCTDC parameter files from per-wire K-beam timing offsets (xt_wire.C outputs: name plane wire offset[ns] n).

structure mode: per period, wire offset relative to the run's chamber mean (count-weighted over runs) plus the period median
  of the run chamber means; writes a DCTDC file and a structure table (chamber plane wire offset).
apply mode: base DCTDC + structure table + per-chamber global shifts [ns] -> DCTDC file.
p0' = p0 - dt/p1 (time = (tdc - p0) * p1), i.e. the drift time of every hit of that wire changes by +dt.
"""
import argparse, collections, statistics
DET = {'BLC1a': 101, 'BLC1b': 102, 'BLC2a': 103, 'BLC2b': 104}

def read_offsets(path):
    rows = []
    for l in open(path):
        nm, pl, w, o, n = l.split()
        rows.append((nm[:5], int(pl), int(w), float(o), float(n)))
    return rows

def structure(files, min_hits):
    resid = collections.defaultdict(lambda: [0.0, 0.0])  # (ch, pl, w) -> [sum o*n, sum n]
    glob = collections.defaultdict(list)
    for f in files:
        rows = read_offsets(f)
        g = collections.defaultdict(lambda: [0.0, 0.0])
        for ch, pl, w, o, n in rows:
            g[ch][0] += o * n; g[ch][1] += n
        gm = {ch: s / n for ch, (s, n) in g.items()}
        for ch, v in gm.items():
            glob[ch].append(v)
        for ch, pl, w, o, n in rows:
            r = resid[(ch, pl, w)]; r[0] += (o - gm[ch]) * n; r[1] += n
    half = collections.defaultdict(lambda: [0.0, 0.0])
    for (ch, pl, w), (s, n) in resid.items():
        h = half[(ch, pl, w >= 16)]; h[0] += s; h[1] += n
    G = {ch: statistics.median(v) for ch, v in glob.items()}
    S = {}
    for ch in DET:
        for pl in range(8):
            for w in range(32):
                s, n = resid.get((ch, pl, w), [0.0, 0.0])
                if n >= min_hits:
                    S[(ch, pl, w)] = s / n
                else:
                    hs, hn = half.get((ch, pl, w >= 16), [0.0, 0.0])
                    S[(ch, pl, w)] = hs / hn if hn > 0 else 0.0
    return S, G, glob

def write_dctdc(base, out, shift, note):
    inv = {v: k for k, v in DET.items()}
    with open(base) as fi, open(out, 'w') as fo:
        fo.write(f'# {note}\n')
        for l in fi:
            t = l.split()
            if l.startswith('#') or len(t) < 5 or int(t[0]) not in inv:
                fo.write(l); continue
            ch = inv[int(t[0])]; pl = int(t[1]); w = int(float(t[2]))
            p0, p1 = float(t[3]), float(t[4])
            dt = shift(ch, pl, w)
            fo.write(f'{t[0]}\t{t[1]}\t{t[2]}\t{p0 - dt / p1:.6f}\t{t[4]}\n')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['structure', 'apply'])
    ap.add_argument('--base', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--files', nargs='*', default=[])
    ap.add_argument('--table', help='structure table (write in structure mode, read in apply mode)')
    ap.add_argument('--glob', nargs='*', default=[], help='apply: CH=dt ... chamber global shifts [ns]')
    ap.add_argument('--min-hits', type=float, default=300)
    ap.add_argument('--note', default='')
    a = ap.parse_args()
    if a.mode == 'structure':
        S, G, glob = structure(a.files, a.min_hits)
        with open(a.table, 'w') as ft:
            ft.write('# chamber plane wire structure_offset[ns]; period global: ' + ' '.join(f'{c}={G[c]:+.3f}' for c in sorted(G)) + '\n')
            for (ch, pl, w), v in sorted(S.items()):
                ft.write(f'{ch} {pl} {w} {v:+.4f}\n')
        write_dctdc(a.base, a.out, lambda ch, pl, w: S[(ch, pl, w)] + G.get(ch, 0.0), a.note)
        for c in sorted(G):
            print(f'{c}: period global {G[c]:+.2f} ns (runs: ' + ' '.join(f'{x:+.2f}' for x in glob[c]) + ')')
    else:
        S = {}
        for l in open(a.table):
            if l.startswith('#'): continue
            ch, pl, w, v = l.split(); S[(ch, int(pl), int(w))] = float(v)
        g = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in a.glob}
        write_dctdc(a.base, a.out, lambda ch, pl, w: S.get((ch, pl, w), 0.0) + g.get(ch, 0.0), a.note)
