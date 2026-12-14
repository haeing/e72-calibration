#!/usr/bin/env python3
# Per-run K-beam normalization table from the K18Tracking kbeam flags (usr/UserK18Tracking.cc).
# K-beam trigger events: trig_pat segment 19 (TRIG-D-PS, KBeam x1/600; Nov 2025 from 2372, before 2372 segment 19 is
# Beam x1/3000 or empty); 16 for the K-beam-only runs (SEG16).
#   f_K       = N(kbeamK == 1) / N(trigger)
#   eps_BLC   = N(kbeamTrack >= 0) / N(kbeamK == 1)
#   eps_inBac = N(kbeamInBac == 1) / N(kbeamTrack >= 0)       (track crosses the BAC radiator face)
#   eps_bac0  = N(kbeamSel == 1) / N(kbeamInBac == 1)          (no in-time BAC hit)
#   f_sel     = N(kbeamSel == 1) / N(trigger)
# Runs: those of param-e72 tables/runs.tsv; Nov 2025 runs before 2454 without a K18Tracking DST enter with
# zero trigger counts (ratios: averages, base: scaler).
# Measured ratios (flag run): runs with >= MINTRIG K-beam trigger events (Nov 2025: from 2372, or a K-beam-only run).
# Otherwise (flag avg:<block>) the trigger-weighted average of the measured runs of the same block (BLOCKS, Nov 2025
# 735 MeV/c; f_K differs between 2372-2388 and 2408-; 2485-2487 had another beam and trigger set), else of the
# Nov 2025 measured runs of the same momentum outside 2485-2487, or of the 2026 beam time.
# N_K (true K, no BLC requirement) and N_K_sel (kbeamSel); K-Beam and DAQ-Eff of the scaler are listed for every run with a scaler.
# N_K: scaler K-Beam x DAQ-Eff (param-e72 tables/scaler.tsv) x f_K for every run with a scaler file (all Nov 2025 and
# Apr 2026 runs, part of Nov 2026); Nov 2026 runs without a scaler file: N(trigger) x 600 (TRIG-D prescale; K-beam-only
# runs: all events x PSRUN) x f_K, no base count if they have no K-beam trigger event either (base none, N_K nan).
#   python3 kbeam-run-table.py result/kbeam_runs [--recount]
# Output: <out>.tsv (per run), <out>_summary.tsv (per beam time, momentum, target), <out>_counts.tsv (cache);
# the two tables are also copied to param-e72/tables/kbeam.tsv and kbeam_summary.tsv.

import os, sys
from multiprocessing import Pool
import ROOT

KDIR = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/blc/k18'  # K18Tracking with the per-run BLC DCTDC / per-beam-time XT (blc/)
RUNS = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables/runs.tsv')
SCAL = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables/scaler.tsv')
SEG16 = (2294, 2448, 2609, 3773, 4323, 4325, 4360, 4388, 4392, 4406, 4413, 4456)  # K-beam-only runs: all events are K-beam triggers (TRIG-A-PS, seg 16)
TABLES = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables')  # kbeam.tsv, kbeam_summary.tsv
PS26 = 600.
MINTRIG = 3000  # fewer K-beam trigger events: block average
# Nov 2025 735 MeV/c blocks for the averages; 2213-2371 has no K-beam trigger in the physics runs: 2294 (K-beam only)
BLOCKS = [(2213, 2371), (2372, 2407), (2408, 2484), (2485, 2487)]


def block(r):
    for lo, hi in BLOCKS:
        if lo <= r <= hi:
            return f'{lo}-{hi}'
    return None


EXCLUDE = {4578: 'no BLC track reconstructed in the K18Tracking DST'}  # not used: no N_K, not in averages or sums
PSRUN = {4323: 8., 4325: 8., 4360: 10., 4388: 9., 4392: 9., 4406: 11., 4456: 10.}  # K-beam-only runs of Nov 2026 without a scaler file: prescale of the K-beam trigger (all events bit 16)


def num(v):
    # numbers in the tables at full precision (no rounding): integers as integers, other floats as repr
    if not isinstance(v, float):
        return str(v)
    if v != v:
        return 'nan'
    return f'{v:.0f}' if v.is_integer() and abs(v) < 1e15 else repr(v)


def count(r):
    ROOT.gROOT.SetBatch(True)
    f = f'{KDIR}/run{r:05d}_K18Tracking.root'
    seg = 16 if r in SEG16 else 19
    d = ROOT.RDataFrame('k18', f).Filter(f'ROOT::VecOps::Sum(trig_pat == {seg}) > 0')
    c = [d.Count(), d.Filter('kbeamK == 1').Count(), d.Filter('kbeamK == 1 && kbeamTrack >= 0').Count(),
         d.Filter('kbeamK == 1 && kbeamTrack >= 0 && kbeamInBac == 1').Count(), d.Filter('kbeamSel == 1').Count()]
    return r, seg, [int(x.GetValue()) for x in c]


def main():
    out = sys.argv[1]
    info = {}
    for l in open(RUNS):
        x = l.rstrip('\n').split('\t')
        if x[0].isdigit():
            info[int(x[0])] = (x[1], x[4], x[3], x[5], x[6])
    sc = {}  # K-Beam x DAQ-Eff
    for l in open(SCAL):
        x = l.rstrip('\n').split('\t')
        if x[0].isdigit() and x[5] and x[27]:
            sc[int(x[0])] = (float(x[5]), float(x[27]))
    runs = sorted(int(f[3:8]) for f in os.listdir(KDIR) if f.endswith('_K18Tracking.root') and f.startswith('run'))
    cache = f'{out}_counts.tsv'  # counts per run (remade with --recount)
    if os.path.exists(cache) and '--recount' not in sys.argv:
        res = [(int(x[0]), int(x[1]), [int(v) for v in x[2:]]) for x in (l.split() for l in open(cache))]
    else:
        with Pool(24) as p:
            res = sorted(p.map(count, runs))
        with open(cache, 'w') as o:
            for r, seg, n in res:
                o.write(f'{r} {seg} ' + ' '.join(map(str, n)) + '\n')
    # runs of tables/runs.tsv only; Nov 2025 runs before 2454 without a K18Tracking DST (ratios are averages
    # there anyway) enter with zero counts and the scaler base
    have = {r for r, _, _ in res}
    res = [x for x in res if x[0] in info]
    res += [(r, 19, [0] * 5) for r in info if r not in have and info[r][0] == '2025Nov' and r < 2454 and r in sc]
    res.sort()
    def measured(r, bt, n):
        if r in EXCLUDE or n[0] < MINTRIG:
            return False
        return bt != '2025Nov' or r >= 2372 or r in SEG16

    avg, avgb, avg26 = {}, {}, {}
    for r, seg, n in res:
        bt = info.get(r, ('',))[0]
        if not measured(r, bt, n):
            continue
        if bt == '2025Nov':
            tgts = [avgb.setdefault(block(r), [0] * 5)] if block(r) else []
            if block(r) != '2485-2487':
                tgts.append(avg.setdefault(info[r][1], [0] * 5))
        else:
            tgts = [avg26.setdefault(bt, [0] * 5)]
        for a in tgts:
            for i in range(5):
                a[i] += n[i]
    rows = []
    for r, seg, n in res:
        bt, mom, lst, typ, tgt = info.get(r, ('?',) * 5)
        if measured(r, bt, n):
            m, flag = n, 'run'
        elif bt == '2025Nov' and block(r) in avgb and mom == '735':
            m, flag = avgb[block(r)], f'avg:{block(r)}'
        elif bt == '2025Nov':
            m, flag = avg.get(mom, avg.get('735')), f'avg:{mom if mom in avg else "735"}'
        else:  # 2026: average of the runs of the beam time with K-beam triggers
            m, flag = avg26.get(bt), f'avg:{bt}'
        q = lambda a, b: a / b if b else float('nan')
        fk, eb, ei, e0, fs = q(m[1], m[0]), q(m[2], m[1]), q(m[3], m[2]), q(m[4], m[3]), q(m[4], m[0])
        kb, de = sc.get(r, (float('nan'), float('nan')))
        if bt == '2025Nov' or (kb == kb and de == de):  # scaler K-Beam x DAQ-Eff wherever a scaler file exists
            base, src = kb * de, 'scaler'
        else:
            ps = PSRUN.get(r, PS26)
            base, src = (n[0] * ps, f'trigx{ps:.0f}') if n[0] else (float('nan'), 'none')
        if r in EXCLUDE:
            base, src, flag = float('nan'), 'none', 'excluded'
        rows.append((r, bt, mom, tgt, typ, lst, seg, *n, fk, eb, ei, e0, fs, flag, kb, de, src, base, base * fk, base * fs))
    hdr = ('run', 'beamtime', 'mom', 'target', 'type', 'list', 'trigseg', 'n_trig', 'n_K', 'n_trk', 'n_inBac', 'n_sel', 'f_K', 'eps_BLC',
           'eps_inBac', 'eps_bac0', 'f_sel', 'ratios', 'KBeam', 'DAQ_eff', 'base', 'base_value', 'N_K', 'N_K_sel')
    with open(f'{out}.tsv', 'w') as o:
        o.write('# kbeam-run-table.py: K-beam trigger counts and ratios per run (ratios run: measured, avg:<block>: '
                'average of the measured runs of the block), base = scaler K-Beam x DAQ-Eff, or N_trig x 600 for runs without a scaler file\n')
        o.write('\t'.join(hdr) + '\n')
        for x in rows:
            o.write('\t'.join(num(v) for v in x) + '\n')
    H = {h: i for i, h in enumerate(hdr)}
    # sums per (beam time, momentum, target): K-Beam scaler and K-Beam-weighted DAQ-Eff of the runs with a
    # scaler, base, N_K and N_K_sel of the runs with N_K
    tot = {}
    for x in rows:
        if x[H['type']] != 'E72Physics' or x[0] in EXCLUDE:  # Beam / KBeam runs are not part of the physics normalization
            continue
        k = (x[H['beamtime']], x[H['mom']], x[H['target']], x[H['type']]); t = tot.setdefault(k, [0, 0, 0., 0., 0., 0., 0.]); t[0] += 1
        if x[H['KBeam']] == x[H['KBeam']]:
            t[2] += x[H['KBeam']]; t[3] += x[H['KBeam']] * x[H['DAQ_eff']]
        if x[H['N_K']] == x[H['N_K']]:
            t[1] += 1; t[4] += x[H['base_value']]; t[5] += x[H['N_K']]; t[6] += x[H['N_K_sel']]
    for t in tot.values():
        t[3] = t[3] / t[2] if t[2] else float('nan')
    summ = ['beamtime\tmom\ttarget\ttype\truns\truns_with_N_K\tKBeam\tDAQ_eff\tbase\tN_K\tN_K_sel']
    for k, t in sorted(tot.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3] != 'E72Physics', kv[0][3])):
        summ.append('\t'.join([k[0], k[1], k[2], k[3], str(t[0]), str(t[1])] + [num(v) for v in t[2:]]))
    with open(f'{out}_summary.tsv', 'w') as o:
        o.write('# kbeam-run-table.py: sums over the E72Physics runs (Beam / KBeam runs not included); KBeam (scaler) and DAQ_eff (KBeam weighted) over runs with a '
                'scaler; base, N_K, N_K_sel over runs with N_K\n' + '\n'.join(summ) + '\n')
    if TABLES:  # copy for param-e72/tables
        import shutil
        shutil.copy(f'{out}.tsv', f'{TABLES}/kbeam.tsv'); shutil.copy(f'{out}_summary.tsv', f'{TABLES}/kbeam_summary.tsv')
    print('\n'.join(summ))
    write_txt(f'{out}.txt', hdr, rows, tot)
    if '--wiki' in sys.argv:
        write_wiki(sys.argv[sys.argv.index('--wiki') + 1], hdr, rows, tot)


def stats(hdr, rows):
    # medians of the measured ratios per (beam time, momentum, Nov 2025 735 block)
    import statistics
    H = {h: i for i, h in enumerate(hdr)}; g = {}
    for x in rows:
        if x[H['ratios']] == 'run':
            b = (block(x[0]) or '') if x[H['beamtime']] == '2025Nov' and x[H['mom']] == '735' else ''
            g.setdefault((x[H['beamtime']], x[H['mom']], b), []).append(x)
    out = {}
    for k, xs in sorted(g.items()):
        out[k] = [len(xs)] + [statistics.median(x[H[c]] for x in xs) for c in ('f_K', 'eps_BLC', 'eps_inBac', 'eps_bac0', 'f_sel')]
    return out


def write_txt(path, hdr, rows, tot):
    H = {h: i for i, h in enumerate(hdr)}
    with open(path, 'w') as o:
        o.write('K-beam normalization per run (kbeam-run-table.py)\n'
                'N_K = base x f_K, N_K_sel = base x f_sel (selected K-, kbeamSel == 1)\n'
                'base: scaler K-Beam x DAQ-Eff; runs without a scaler file: TRIG-D-PS events x 600 (K-beam-only runs: all events x PSRUN)\n'
                f'ratios avg:<block>: runs with < {MINTRIG} K-beam triggers (before 2372 in Nov 2025: none) use the average of the block\n'
                'ratios excluded: run not used (' + '; '.join(f'{r} {w}' for r, w in EXCLUDE.items()) + ')\n\n')
        o.write(f"{'beam time':9} {'mom':>4} {'target':6} {'type':10} {'runs':>5} {'w/ N_K':>6} {'K-Beam':>11} {'DAQ-Eff':>8} {'base':>11} {'N_K':>11} {'N_K_sel':>11}\n")
        for k, t in sorted(tot.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3] != 'E72Physics', kv[0][3])):
            o.write(f'{k[0]:9} {k[1]:>4} {k[2]:6} {k[3]:10} {t[0]:5d} {t[1]:6d} {t[2]:11.4e} {t[3]:8.4f} {t[4]:11.4e} {t[5]:11.4e} {t[6]:11.4e}\n')
        o.write(f"\nmeasured ratios (runs with >= {MINTRIG} K-beam triggers; the other runs use the block averages)\n"
                f"{'beam time':9} {'mom':>4} {'block':>10} {'runs':>5} {'f_K':>7} {'eps_BLC':>8} {'inBac':>7} {'BAC0':>7} {'f_sel':>7}   (medians)\n")
        for k, v in stats(hdr, rows).items():
            o.write(f'{k[0]:9} {k[1]:>4} {k[2]:>10} {v[0]:5d} ' + ' '.join(f'{x:7.4f}' if i else f'{x:8.4f}' for i, x in enumerate(v[1:])) .replace('  ', ' ', 0) + '\n')
        miss = [str(x[0]) for x in rows if x[H['N_K']] != x[H['N_K']] and x[0] not in EXCLUDE]
        o.write(f'\nruns without N_K (no scaler file and no K-beam trigger event): {" ".join(miss)}\n\n')
        cols = ('run', 'beamtime', 'mom', 'target', 'type', 'n_trig', 'f_K', 'eps_BLC', 'eps_inBac', 'eps_bac0', 'f_sel', 'ratios', 'KBeam', 'DAQ_eff', 'base', 'base_value', 'N_K', 'N_K_sel')
        o.write(' '.join(f'{c:>10}' for c in cols) + '\n')
        for x in rows:
            o.write(' '.join(f'{x[H[c]]:>10.4f}' if isinstance(x[H[c]], float) and abs(x[H[c]]) < 10 else
                             f'{x[H[c]]:>10.4g}' if isinstance(x[H[c]], float) else f'{x[H[c]]!s:>10}' for c in cols) + '\n')


def run_info(key):
    # column key of param-e72 tables/runs.tsv per run (kvc_pos: KVC position [mm], note: logbook remarks)
    h, out = None, {}
    for l in open(RUNS):
        x = l.rstrip('\n').split('\t')
        if l.startswith('#'):
            continue
        if h is None:
            h = x; continue
        d = dict(zip(h, x))
        out[int(x[0])] = d.get(key, '')
    return out


def trig_cell(t):
    # wiki cell of the trig column: one trigger per line, no wrapping inside a trigger (non-breaking spaces);
    # the (comment) / (logbook) source tag of runs.tsv is left out
    for tag in ('(comment) ', '(logbook) '):
        if t.startswith(tag):
            t = t[len(tag):]
    return '<br>'.join(x.strip().replace(' ', '&nbsp;') for x in t.split(' | '))


def write_wiki(path, hdr, rows, tot):
    H = {h: i for i, h in enumerate(hdr)}
    L = ['# K⁻ beam count per run', '',
         'Per-run K⁻ count for the normalization of [[K⁻ beam normalization|K-Beam-Normalization]], from the K18Tracking '
         f'kbeam flags of all {len(rows)} runs (K18Tracking with the per-run BLC DCTDC and per-beam-time XT of '
         '[`blc/`](https://github.com/haeing/e72-calibration/blob/main/blc/README.md); '
         '2285–2287 and 2387 have no raw data).', '',
         '- Script: [`kbeam/kbeam-run-table.py`](https://github.com/haeing/e72-calibration/blob/main/kbeam/kbeam-run-table.py)',
         '- Tables: `param-e72/tables/kbeam.tsv` (per run) and `kbeam_summary.tsv` '
         '(`~/data/JPARC2025Nov_root/param-e72/tables/`); text version `kbeam/result/kbeam_runs.txt`', '',
         '## Definitions', '',
         '| quantity | definition |', '|---|---|',
         '| KVC | KVC position [mm] from the pictures (`e72-calibration/kvc-position`), `kvc_pos` of `param-e72/tables/runs.tsv`; the analysis (param-e72 DCGEO) uses the position measured with the beam, 2.1-7.5 mm smaller |',
         '| trig | each trigger recorded by the DAQ with its definition and prescale (1/N), e.g. A: Mp2 \\| B: Fwd \\| C: Beamx/KVCxMp2 (1/800) \\| D: Beam (1/3000); recorded = TRIG-x-PS > 0 in the scaler; definitions: physics trigger set of the beam time, or the trigger named in the DAQ comment of single-trigger runs (Beam, KBeam, FTOF, HTOF calibration); runs without a scaler file: from the DAQ comment or the logbook (`trig` of `param-e72/tables/runs.tsv`) |',
         '| note | `note` of `param-e72/tables/runs.tsv` (logbook remarks, runs added from the logbook) |',
         '| K-beam trigger | TriggerFlag seg 19 (TRIG-D-PS); seg 16 for the K-beam-only runs ' + ', '.join(map(str, SEG16)) + ' |',
         '| f_K | N(kbeamK = 1) / N(K-beam trigger) |',
         '| ε_BLC | N(kbeamTrack ≥ 0) / N(kbeamK = 1) |',
         '| ε_inBac | N(kbeamInBac = 1) / N(kbeamTrack ≥ 0): the BLC track at the BAC z is inside the radiator face '
         '(115 × 115 mm around the DCGEO BAC center, x = −14.2 mm) |',
         '| ε_BAC0 | N(kbeamSel = 1) / N(kbeamInBac = 1): no BAC TDC hit in USER BAC_TDC 700066–718849 ch '
         '(in-time window of the beam-pion BAC signal, checked per run in `kbeam/result/bac_intime_peak.pdf`) |',
         '| f_sel | N(kbeamSel = 1) / N(K-beam trigger) = f_K · ε_BLC · ε_inBac · ε_BAC0 (kbeamSel = kbeamK = 1, '
         'kbeamTrack ≥ 0, kbeamInBac = 1, kbeamBacHit = 0) |',
         '| base | scaler K-Beam × DAQ-Eff (`tables/scaler.tsv`) for every run with a scaler file; Nov 2026 runs without one: TRIG-D-PS events × 600 (K-beam-only runs: all events × ' + ', '.join(f'{v:.0f} for {r}' for r, v in PSRUN.items()) + ') |',
         '| K-Beam, DAQ-Eff | DAQ scaler K-Beam (= TRIG-D before prescale) and DAQ efficiency of the run (`tables/scaler.tsv`; '
         '— where there is no scaler file) |',
         '| N_K | base × f_K: K⁻ through BHT and BH2 in live time, no BLC requirement (BLC efficiency corrected in the analysis) |',
         '| N_K^sel | base × f_sel: K⁻ selected with `kbeamSel = 1` (BLC track, BAC); use it when the beam K⁻ is selected with '
         '`kbeamSel` (N_K × ε_BLC differs from it by < 0.1%) |', '',
         '- DAQ triggers of the physics runs (2025 Nov, 2026 Apr, Nov; logbook, `param-e72/tables/triggers.tsv`): A = KBeam × /KVC × HTOF Mp2 (HTOF seg 6 taken out up to 2347, seg 1 and 6 from 2349 through 2026 Nov, 1-origin; same in the Mp2 of C), B = KBeam × /KVC × HTOF forward (HTOF seg 10–30, 1-origin), '
         'C = Beam × /KVC × HTOF Mp2 (PS 800 up to 2370, 300 in 2372, 200 from 2373), D = Beam ×1/3000 up to 2292, '
         'no D in 2295–2370 (2295–2302: no TRIG-D-PS event although the DAQ comment still lists it), '
         'D = KBeam ×1/600 from 2372.',
         f'- Ratios are measured per run (column `ratios` = run) from the K-beam trigger events when a run has ≥ {MINTRIG} of them: '
         'TRIG-D-PS (KBeam ×1/600), in Nov 2025 from 2372 on, or all events of the K-beam-only runs (' + ', '.join(map(str, SEG16)) + '). '
         'The other runs use the trigger-weighted average of the measured runs of their block (`ratios` = avg:<block>). '
         'Nov 2025 735 MeV/c blocks: 2213–2371 (no K-beam trigger in the physics runs; measured only in 2294), '
         '2372–2407 (f_K ≈ 0.835), 2408–2484 (f_K ≈ 0.89), 2485–2487 (other beam, K/π ≈ 0.15, and trigger set; kept out of the other averages). '
         'Other momenta: average of the measured Nov 2025 runs of the momentum; 2026: of the beam time.',
         '- Not used (column `ratios` = excluded; no N_K, not in the averages or sums): '
         + '; '.join(f'{r} ({w})' for r, w in EXCLUDE.items()) + '.',
         '- Base: the scaler wherever a scaler file exists (all Nov 2025 and Apr 2026 runs, part of Nov 2026); '
         'Nov 2026 runs without one use TRIG-D-PS events × prescale, and have no K count if they have no TRIG-D-PS '
         'event either (listed below).', '',
         '## Sum per beam time', '',
         '| beam time | p [MeV/c] | target | run type | runs | runs with N_K | K-Beam (scaler) | DAQ-Eff | base | N_K | N_K^sel |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    g4 = lambda v: '—' if v != v or v == 0 else f'{v:.4g}'
    for k, t in sorted(tot.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3] != 'E72Physics', kv[0][3])):
        L.append(f'| {k[0]} | {k[1]} | {k[2]} | {k[3]} | {t[0]} | {t[1]} | {g4(t[2])} | {"—" if t[3] != t[3] else f"{t[3]:.4f}"} | '
                 f'{g4(t[4])} | {g4(t[5])} | {g4(t[6])} |')
    L += ['', 'K-Beam and DAQ-Eff: sum and K-Beam-weighted mean over the runs with a scaler file; base, N_K, N_K^sel: '
          'sum over the runs with N_K (base: scaler, or TRIG-D-PS events × prescale without a scaler file). Numbers on this page are rounded for reading; '
          '`param-e72/tables/kbeam.tsv` and `kbeam_summary.tsv` have them at full precision '
          '(DAQ-Eff = L1-Acc / L1-Req from the scaler counts, not the 6-digit value printed in the scaler file).', '']
    import statistics
    for bt in ('2026Apr', '2026Nov'):
        v = [x[H['n_trig']] * PS26 / (x[H['KBeam']] * x[H['DAQ_eff']]) for x in rows if x[H['beamtime']] == bt
             and x[H['KBeam']] == x[H['KBeam']] and x[H['n_trig']] >= MINTRIG and x[0] not in SEG16 and x[0] not in EXCLUDE]
        if v:
            L.append(f'- Check {bt}: in the {len(v)} runs with a scaler file and ≥ {MINTRIG} TRIG-D-PS events, TRIG-D-PS events × 600 / (K-Beam × DAQ-Eff) = '
                     f'{statistics.median(v):.4f} (median; {min(v):.3f}–{max(v):.3f}).')
    nb = [x for x in rows if x[H['type']] != 'E72Physics']
    L += ['', f'E72Physics runs only. The {len(nb)} other runs (Beam / KBeam inside the E72Physics run lists; FTOF / HTOFcalib with HS off) ('
          + ', '.join(f'{x[0]} {x[H["type"]]}' for x in nb) + ') are not summed; they are in the per-run table.', '',
          '## Measured ratios (median)', '',
          f'Runs with ≥ {MINTRIG} K-beam triggers (`ratios` = run), per beam time, momentum and Nov 2025 735 MeV/c block.', '',
          '| beam time | p [MeV/c] | block | runs measured | f_K | ε_BLC | ε_inBac | ε_BAC0 | f_sel |', '|---|---|---|---|---|---|---|---|---|']
    for k, v in stats(hdr, rows).items():
        L.append(f'| {k[0]} | {k[1]} | {k[2] or "—"} | {v[0]} | ' + ' | '.join(f'{x:.4f}' for x in v[1:]) + ' |')
    miss = [x for x in rows if x[H['N_K']] != x[H['N_K']] and x[0] not in EXCLUDE]
    L += ['', f'## Runs without N_K ({len(miss)})', '',
          'No K-beam trigger event in the data (only TRIG-A-PS recorded): ' +
          ', '.join(f'{x[0]} ({x[H["type"]]}, {x[H["target"]]})' for x in miss), '',
          '## Per run', '', '<details><summary>all runs</summary>', '',
          '| run | beam time | p | target | KVC [mm] | type | trig | K-beam trig | f_K | ε_BLC | ε_inBac | ε_BAC0 | f_sel | ratios | K-Beam | DAQ-Eff | base | N_K | N_K^sel | note |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    kvc, note, trg = run_info('kvc_pos'), run_info('note'), run_info('trig')
    f = lambda v, d=4: ('—' if v != v else f'{v:.{d}f}') if isinstance(v, float) else str(v)
    g = lambda v: '—' if v != v else f'{v:.4g}'
    for x in rows:
        L.append(f'| {x[0]} | {x[H["beamtime"]]} | {x[H["mom"]]} | {x[H["target"]]} | {kvc.get(x[0]) or "—"} | {x[H["type"]]} | {trig_cell(trg.get(x[0], ""))} | {x[H["n_trig"]]} | '
                 f'{f(x[H["f_K"]])} | {f(x[H["eps_BLC"]])} | {f(x[H["eps_inBac"]])} | {f(x[H["eps_bac0"]])} | {f(x[H["f_sel"]])} | {x[H["ratios"]]} | {g(x[H["KBeam"]])} | {f(x[H["DAQ_eff"]])} | {x[H["base"]]} | '
                 f'{g(x[H["N_K"]])} | {g(x[H["N_K_sel"]])} | {note.get(x[0], "")} |')
    L += ['', '</details>', '']
    open(path, 'w').write('\n'.join(L))


if __name__ == '__main__':
    main()
