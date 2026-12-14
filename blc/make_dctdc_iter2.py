#!/usr/bin/env python3
"""Iteration-2 BLC DCTDC per run.

Inputs: period structure tables struct_<p>.txt (iteration 1) and per-run K-beam per-wire offsets measured with the
iteration-1 period DCTDC (perrun/runNNNNN/k-blc{1,2}.txt: name plane wire offset n).
Structure update: per period, residual of each wire relative to the run's chamber mean, count-weighted over all runs
with >= --min-k K tracks; wires below --min-wire hits take their plane-half mean.
Per-run terms: chamber global = period global + run chamber residual; listed plane-halves (--perrun-half, e.g.
2025nov:BLC2b:0:0 = period:chamber:plane:half) take the run's own half residual instead of the period mean.
Runs without enough K use period values. Writes struct2_<p>.txt, <outdir>/DCTdcParam_e72_runNNNNN, summary.tsv.
"""
import argparse, collections, os
CH = ('BLC1a', 'BLC1b', 'BLC2a', 'BLC2b'); DET = {'BLC1a': 101, 'BLC1b': 102, 'BLC2a': 103, 'BLC2b': 104}
ap = argparse.ArgumentParser()
ap.add_argument('--runs', required=True); ap.add_argument('--perrun', required=True); ap.add_argument('--dctdc', required=True)
ap.add_argument('--base', required=True); ap.add_argument('--outdir', required=True)
ap.add_argument('--min-k', type=float, default=1000); ap.add_argument('--min-wire', type=float, default=300)
ap.add_argument('--perrun-half', nargs='*', default=[])
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)

def load_struct(p):
    f = open(os.path.join(a.dctdc, f'struct_{p}.txt')); h = f.readline()
    G = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in h.split('period global:')[1].split()}
    S = {}
    for l in f:
        c, pl, w, v = l.split(); S[(c, int(pl), int(w))] = float(v)
    return S, G

def load_run(r):
    d = os.path.join(a.perrun, f'run{r:05d}'); nk = 0.0
    bt = os.path.join(d, 'btof.txt')
    if os.path.exists(bt):
        t = open(bt).read().split()
        if len(t) > 5 and t[2] == 'WIN': nk = float(t[5])
    rows = []
    for f in ('k-blc1.txt', 'k-blc2.txt'):
        fp = os.path.join(d, f)
        if os.path.exists(fp):
            for x in open(fp):
                nm, pl, w, o, n = x.split(); rows.append((nm[:5], int(pl), int(w), float(o), float(n)))
    g = collections.defaultdict(lambda: [0.0, 0.0])
    for c, pl, w, o, n in rows: g[c][0] += o * n; g[c][1] += n
    ok = nk >= a.min_k and all(g[c][1] > 0 for c in CH)
    gm = {c: g[c][0] / g[c][1] for c in CH} if ok else None
    return ok, nk, rows, gm

runs = [(int(l.split()[0]), l.split()[1]) for l in open(a.runs) if l.strip()]
data = {r: load_run(r) for r, p in runs}
special = collections.defaultdict(set)
for s in a.perrun_half:
    p, c, pl, h = s.split(':'); special[p].add((c, int(pl), int(h)))
S2 = {}; G = {}; load_struct.cache = {}
for p in sorted(set(p for r, p in runs)):
    S, G[p] = load_struct(p); load_struct.cache[p] = S
    acc = collections.defaultdict(lambda: [0.0, 0.0])
    for r, pp in runs:
        ok, nk, rows, gm = data[r]
        if pp != p or not ok: continue
        for c, pl, w, o, n in rows:
            x = acc[(c, pl, w)]; x[0] += (o - gm[c]) * n; x[1] += n
    half = collections.defaultdict(lambda: [0.0, 0.0])
    for (c, pl, w), (s, n) in acc.items():
        h = half[(c, pl, int(w >= 16))]; h[0] += s; h[1] += n
    out = {}
    for k, v in S.items():
        c, pl, w = k; s, n = acc.get(k, (0.0, 0.0))
        if n >= a.min_wire: d = s / n
        else:
            hs, hn = half.get((c, pl, int(w >= 16)), (0.0, 0.0)); d = hs / hn if hn > 0 else 0.0
        out[k] = v + d
    S2[p] = out
    with open(os.path.join(a.dctdc, f'struct2_{p}.txt'), 'w') as f:
        f.write(f'# iteration 2 (all runs >= {a.min_k:.0f} K); period global: ' + ' '.join(f'{c}={G[p][c]:+.3f}' for c in CH) + '\n')
        for k in sorted(out): f.write(f'{k[0]} {k[1]} {k[2]} {out[k]:+.4f}\n')

base = open(a.base).read().splitlines(True); inv = {v: k for k, v in DET.items()}
summ = open(os.path.join(a.outdir, 'summary.tsv'), 'w')
summ.write('run\tperiod\tnK\tBLC1a\tBLC1b\tBLC2a\tBLC2b\tsource\tperrun_halves\n')
for r, p in runs:
    ok, nk, rows, gm = data[r]
    tot = {c: G[p][c] + (gm[c] if ok else 0.0) for c in CH}
    extra = {}
    if ok:
        for (c, pl, h) in special[p]:
            s = n = 0.0
            for cc, ppl, w, o, nn in rows:
                if cc == c and ppl == pl and int(w >= 16) == h: s += (o - gm[c]) * nn; n += nn
            if n > 200: extra[(c, pl, h)] = s / n  # run's own half residual replaces the period mean of the update
    # period-mean residual of that half (already inside S2) must be removed when the run's own value is used
    note = f'# BLC t0 run {r} (iteration 2): structure {p} all-run K + chamber globals ' + ' '.join(f'{c}={tot[c]:+.3f}' for c in CH) + \
           (' (run K residual)' if ok else ' (period value, no K)') + ''.join(f'; per-run half {c}-p{pl}-h{h} {v:+.2f}' for (c, pl, h), v in extra.items()) + '; base DCTdcParam_run03773\n'
    # half mean of the period update, for replacement
    def half_mean(c, pl, h):
        ws = [w for w in range(32) if int(w >= 16) == h]
        return sum(S2[p][(c, pl, w)] - load_struct.cache[p][(c, pl, w)] for w in ws) / len(ws)
    with open(os.path.join(a.outdir, f'DCTdcParam_e72_run{r:05d}'), 'w') as fo:
        fo.write(note)
        for l in base:
            t = l.split()
            if l.startswith('#') or len(t) < 5 or int(t[0]) not in inv: fo.write(l); continue
            c = inv[int(t[0])]; pl = int(t[1]); w = int(float(t[2])); p0, p1 = float(t[3]), float(t[4])
            dt = S2[p][(c, pl, w)] + tot[c]
            k = (c, pl, int(w >= 16))
            if k in extra: dt += extra[k] - half_mean(*k)
            fo.write(f'{t[0]}\t{t[1]}\t{t[2]}\t{p0 - dt / p1:.6f}\t{t[4]}\n')
    summ.write(f'{r}\t{p}\t{nk:.0f}\t' + '\t'.join(f'{tot[c]:+.3f}' for c in CH) + f'\t{"run" if ok else "period"}\t' +
               ','.join(f'{c}-p{pl}-h{h}={v:+.2f}' for (c, pl, h), v in extra.items()) + '\n')
summ.close()
