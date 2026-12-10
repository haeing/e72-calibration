#!/usr/bin/env python3
# Per-run K-beam normalization table from the K18Tracking kbeam flags (usr/UserK18Tracking.cc).
# K-beam trigger events: trig_pat segment 19 (TRIG-D-PS); 16 for the K-beam-only runs 2448, 4323, 4325.
#   f_K       = N(kbeamK == 1) / N(trigger)
#   eps_BLC   = N(kbeamTrack >= 0) / N(kbeamK == 1)
#   eps_inBac = N(kbeamInBac == 1) / N(kbeamTrack >= 0)       (track crosses the BAC radiator face)
#   eps_bac0  = N(kbeamSel == 1) / N(kbeamInBac == 1)          (no in-time BAC hit)
#   f_sel     = N(kbeamSel == 1) / N(trigger)
# Runs before 2454 (trig_pat 19 is not TRIG-D-PS there) and runs without K-beam trigger events: no measured
# ratios (flag avg): trigger-weighted average of the Nov 2025 runs from 2454 on with the same momentum, or of
# the runs of the same 2026 beam time with K-beam triggers.
# N_K (true K, no BLC requirement) and N_K_sel (kbeamSel); K-Beam and DAQ-Eff of the scaler are listed for every run with a scaler.
# N_K: Nov 2025 scaler K-Beam x DAQ-Eff (param-e72 tables/scaler.tsv) x f_K;
# Apr / Nov 2026 (scalers empty) N(trigger) x 600 (TRIG-D prescale; x 8 for 4323, 4325) x f_K; 2026 runs
# without K-beam trigger events (only TRIG-A-PS recorded) have no base count (base none, N_K nan).
#   python3 kbeam-run-table.py result/kbeam_runs [--recount]
# Output: <out>.tsv (per run), <out>_summary.tsv (per beam time, momentum, target), <out>_counts.tsv (cache);
# the two tables are also copied to param-e72/tables/kbeam.tsv and kbeam_summary.tsv.

import os, sys
from multiprocessing import Pool
import ROOT

KDIR = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/kbeam'
RUNS = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables/runs.tsv')
SCAL = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables/scaler.tsv')
SEG16 = (2448, 4323, 4325)
TABLES = os.path.expanduser('~/data/JPARC2025Nov_root/param-e72/tables')  # kbeam.tsv, kbeam_summary.tsv
PS26 = 600.
EXCLUDE = {4578: 'no BLC track reconstructed in the K18Tracking DST'}  # not used: no N_K, not in averages or sums
PSRUN = {4323: 8., 4325: 8.}  # K-beam-only runs of Nov 2026: K-beam x 1/8, all events bit 16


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
    # averages for runs before 2454: Nov 2025 runs >= 2454 of the same momentum, trigger weighted
    avg = {}
    for r, seg, n in res:
        if r >= 2454 and info.get(r, ('',))[0] == '2025Nov' and n[0] > 0 and r not in EXCLUDE:
            a = avg.setdefault(info[r][1], [0] * 5)
            for i in range(5):
                a[i] += n[i]
    avg26 = {}
    for r, seg, n in res:
        if info.get(r, ('',))[0] in ('2026Apr', '2026Nov') and n[0] > 0 and r not in EXCLUDE:
            a = avg26.setdefault(info[r][0], [0] * 5)
            for i in range(5):
                a[i] += n[i]
    rows = []
    for r, seg, n in res:
        bt, mom, lst, typ, tgt = info.get(r, ('?',) * 5)
        # no measured ratios: before 2454 (bit 19 not TRIG-D-PS) or no K-beam trigger event recorded
        pre = (bt == '2025Nov' and r < 2454) or n[0] == 0
        m = avg.get(mom) if pre else n
        if pre and m is None:
            m = avg.get('735')
        if pre and bt != '2025Nov':  # 2026: average of the runs of the beam time with K-beam triggers
            m = avg26.get(bt)
        q = lambda a, b: a / b if b else float('nan')
        fk, eb, ei, e0, fs = q(m[1], m[0]), q(m[2], m[1]), q(m[3], m[2]), q(m[4], m[3]), q(m[4], m[0])
        flag = 'avg' if pre else 'run'
        kb, de = sc.get(r, (float('nan'), float('nan')))
        if bt == '2025Nov':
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
        o.write('# kbeam-run-table.py: K-beam trigger counts and ratios per run (ratios avg: Nov 2025 >= 2454 '
                'average of the same momentum), base = scaler K-Beam x DAQ-Eff (Nov 2025) or N_trig x 600 (2026)\n')
        o.write('\t'.join(hdr) + '\n')
        for x in rows:
            o.write('\t'.join(('nan' if v != v else f'{v:.4f}' if v < 10 else f'{v:.0f}') if isinstance(v, float) else str(v)
                              for v in x) + '\n')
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
        summ.append(f'{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{t[0]}\t{t[1]}\t{t[2]:.4e}\t{t[3]:.4f}\t{t[4]:.4e}\t{t[5]:.4e}\t{t[6]:.4e}')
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
    # medians of the measured ratios per (beam time, momentum), runs with >= 500 K-beam triggers
    import statistics
    H = {h: i for i, h in enumerate(hdr)}; g = {}
    for x in rows:
        if x[H['ratios']] == 'run' and x[H['n_trig']] >= 500:
            g.setdefault((x[H['beamtime']], x[H['mom']]), []).append(x)
    out = {}
    for k, xs in sorted(g.items()):
        out[k] = [len(xs)] + [statistics.median(x[H[c]] for x in xs) for c in ('f_K', 'eps_BLC', 'eps_inBac', 'eps_bac0', 'f_sel')]
    return out


def write_txt(path, hdr, rows, tot):
    H = {h: i for i, h in enumerate(hdr)}
    with open(path, 'w') as o:
        o.write('K-beam normalization per run (kbeam-run-table.py)\n'
                'N_K = base x f_K, N_K_sel = base x f_sel (selected K-, kbeamSel == 1)\n'
                'base: Nov 2025 scaler K-Beam x DAQ-Eff; 2026 TRIG-D-PS events x 600 (x 8 for 4323, 4325)\n'
                'ratios avg: runs before 2454 or without K-beam trigger events use the average of the period\n'
                'ratios excluded: run not used (' + '; '.join(f'{r} {w}' for r, w in EXCLUDE.items()) + ')\n\n')
        o.write(f"{'beam time':9} {'mom':>4} {'target':6} {'type':10} {'runs':>5} {'w/ N_K':>6} {'K-Beam':>11} {'DAQ-Eff':>8} {'base':>11} {'N_K':>11} {'N_K_sel':>11}\n")
        for k, t in sorted(tot.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3] != 'E72Physics', kv[0][3])):
            o.write(f'{k[0]:9} {k[1]:>4} {k[2]:6} {k[3]:10} {t[0]:5d} {t[1]:6d} {t[2]:11.4e} {t[3]:8.4f} {t[4]:11.4e} {t[5]:11.4e} {t[6]:11.4e}\n')
        o.write(f"\nmeasured ratios (runs from 2454 on with >= 500 K-beam triggers; the other runs use these averages)\n"
                f"{'beam time':9} {'mom':>4} {'runs':>5} {'f_K':>7} {'eps_BLC':>8} {'inBac':>7} {'BAC0':>7} {'f_sel':>7}   (medians)\n")
        for k, v in stats(hdr, rows).items():
            o.write(f'{k[0]:9} {k[1]:>4} {v[0]:5d} ' + ' '.join(f'{x:7.4f}' if i else f'{x:8.4f}' for i, x in enumerate(v[1:])) .replace('  ', ' ', 0) + '\n')
        miss = [str(x[0]) for x in rows if x[H['N_K']] != x[H['N_K']] and x[0] not in EXCLUDE]
        o.write(f'\nruns without N_K (no K-beam trigger event, 2026 count from TRIG-D-PS only): {" ".join(miss)}\n\n')
        cols = ('run', 'beamtime', 'mom', 'target', 'type', 'n_trig', 'f_K', 'eps_BLC', 'eps_inBac', 'eps_bac0', 'f_sel', 'ratios', 'KBeam', 'DAQ_eff', 'base', 'base_value', 'N_K', 'N_K_sel')
        o.write(' '.join(f'{c:>10}' for c in cols) + '\n')
        for x in rows:
            o.write(' '.join(f'{x[H[c]]:>10.4f}' if isinstance(x[H[c]], float) and abs(x[H[c]]) < 10 else
                             f'{x[H[c]]:>10.4g}' if isinstance(x[H[c]], float) else f'{x[H[c]]!s:>10}' for c in cols) + '\n')


def write_wiki(path, hdr, rows, tot):
    H = {h: i for i, h in enumerate(hdr)}
    L = ['# K⁻ beam count per run', '',
         'Per-run K⁻ count for the normalization of [[K⁻ beam normalization|K-Beam-Normalization]], from the K18Tracking '
         'kbeam flags of all 306 runs.', '',
         '- Script: [`kbeam/kbeam-run-table.py`](https://github.com/haeing/e72-calibration/blob/main/kbeam/kbeam-run-table.py)',
         '- Tables: `param-e72/tables/kbeam.tsv` (per run) and `kbeam_summary.tsv` '
         '(`~/data/JPARC2025Nov_root/param-e72/tables/`); text version `kbeam/result/kbeam_runs.txt`', '',
         '## Definitions', '',
         '| quantity | definition |', '|---|---|',
         '| K-beam trigger | TriggerFlag seg 19 (TRIG-D-PS); seg 16 for the K-beam-only runs 2448, 4323, 4325 |',
         '| f_K | N(kbeamK = 1) / N(K-beam trigger) |',
         '| ε_BLC | N(kbeamTrack ≥ 0) / N(kbeamK = 1) |',
         '| ε_inBac | N(kbeamInBac = 1) / N(kbeamTrack ≥ 0): the BLC track at the BAC z is inside the radiator face '
         '(115 × 115 mm around the DCGEO BAC center, x = −14.2 mm) |',
         '| ε_BAC0 | N(kbeamSel = 1) / N(kbeamInBac = 1): no BAC TDC hit in USER BAC_TDC 700066–718849 ch '
         '(in-time window of the beam-pion BAC signal, checked per run in `kbeam/result/bac_intime_peak.pdf`) |',
         '| f_sel | N(kbeamSel = 1) / N(K-beam trigger) = f_K · ε_BLC · ε_inBac · ε_BAC0 (kbeamSel = kbeamK = 1, '
         'kbeamTrack ≥ 0, kbeamInBac = 1, kbeamBacHit = 0) |',
         '| base | Nov 2025: scaler K-Beam × DAQ-Eff (`tables/scaler.tsv`); 2026: TRIG-D-PS events × 600 (× 8 for 4323, 4325) |',
         '| K-Beam, DAQ-Eff | DAQ scaler K-Beam (= TRIG-D before prescale) and DAQ efficiency of the run (`tables/scaler.tsv`; '
         'shown for 2026 too where a scaler file exists, but not used there) |',
         '| N_K | base × f_K: K⁻ through BHT and BH2 in live time, no BLC requirement (BLC efficiency corrected in the analysis) |',
         '| N_K^sel | base × f_sel: K⁻ selected with `kbeamSel = 1` (BLC track, BAC); use it when the beam K⁻ is selected with '
         '`kbeamSel` (N_K × ε_BLC differs from it by < 0.1%) |', '',
         '- Runs before 2454 (bit 19 is not TRIG-D-PS) and runs without K-beam trigger events: no measured ratios; '
         'the trigger-weighted average of the runs from 2454 on with the same momentum (Nov 2025) or of the same '
         'beam time (2026) is used (column `ratios` = avg).',
         '- Not used (column `ratios` = excluded; no N_K, not in the averages or sums): '
         + '; '.join(f'{r} ({w})' for r, w in EXCLUDE.items()) + '.',
         '- 2026: the count is from TRIG-D-PS events × prescale for all runs (most Nov 2026 runs have no scaler '
         'file). Runs with only TRIG-A-PS recorded have no K count (listed below).', '',
         '## Sum per beam time', '',
         '| beam time | p [MeV/c] | target | run type | runs | runs with N_K | K-Beam (scaler) | DAQ-Eff | base | N_K | N_K^sel |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    g4 = lambda v: '—' if v != v or v == 0 else f'{v:.4g}'
    for k, t in sorted(tot.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3] != 'E72Physics', kv[0][3])):
        L.append(f'| {k[0]} | {k[1]} | {k[2]} | {k[3]} | {t[0]} | {t[1]} | {g4(t[2])} | {"—" if t[3] != t[3] else f"{t[3]:.4f}"} | '
                 f'{g4(t[4])} | {g4(t[5])} | {g4(t[6])} |')
    L += ['', 'K-Beam and DAQ-Eff: sum and K-Beam-weighted mean over the runs with a scaler file; base, N_K, N_K^sel: '
          'sum over the runs with N_K (2026 base = TRIG-D-PS events × prescale).', '']
    import statistics
    for bt in ('2026Apr', '2026Nov'):
        v = [x[H['base_value']] / (x[H['KBeam']] * x[H['DAQ_eff']]) for x in rows if x[H['beamtime']] == bt
             and x[H['KBeam']] == x[H['KBeam']] and x[H['base_value']] == x[H['base_value']]]
        if v:
            L.append(f'- Check {bt}: in the {len(v)} runs with both, TRIG-D-PS events × 600 / (K-Beam × DAQ-Eff) = '
                     f'{statistics.median(v):.4f} (median; {min(v):.3f}–{max(v):.3f}).')
    nb = [x for x in rows if x[H['type']] != 'E72Physics']
    L += ['', f'E72Physics runs only. The {len(nb)} Beam / KBeam runs inside the E72Physics run lists ('
          + ', '.join(f'{x[0]} {x[H["type"]]}' for x in nb) + ') are not summed; they are in the per-run table.', '',
          '## Measured ratios (median)', '',
          'Only runs from 2454 on with ≥ 500 K-beam triggers measure the ratios (runs before 2454 use these averages), '
          'so `runs` here is smaller than the number of runs of the beam time.', '',
          '| beam time | p [MeV/c] | runs measured | f_K | ε_BLC | ε_inBac | ε_BAC0 | f_sel |', '|---|---|---|---|---|---|---|---|']
    for k, v in stats(hdr, rows).items():
        L.append(f'| {k[0]} | {k[1]} | {v[0]} | ' + ' | '.join(f'{x:.4f}' for x in v[1:]) + ' |')
    miss = [x for x in rows if x[H['N_K']] != x[H['N_K']] and x[0] not in EXCLUDE]
    L += ['', f'## Runs without N_K ({len(miss)})', '',
          'No K-beam trigger event in the data (only TRIG-A-PS recorded): ' +
          ', '.join(f'{x[0]} ({x[H["type"]]}, {x[H["target"]]})' for x in miss), '',
          '## Per run', '', '<details><summary>all runs</summary>', '',
          '| run | beam time | p | target | type | K-beam trig | f_K | ε_BLC | ε_inBac | ε_BAC0 | f_sel | ratios | K-Beam | DAQ-Eff | base | N_K | N_K^sel |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    f = lambda v, d=4: ('—' if v != v else f'{v:.{d}f}') if isinstance(v, float) else str(v)
    g = lambda v: '—' if v != v else f'{v:.4g}'
    for x in rows:
        L.append(f'| {x[0]} | {x[H["beamtime"]]} | {x[H["mom"]]} | {x[H["target"]]} | {x[H["type"]]} | {x[H["n_trig"]]} | '
                 f'{f(x[H["f_K"]])} | {f(x[H["eps_BLC"]])} | {f(x[H["eps_inBac"]])} | {f(x[H["eps_bac0"]])} | {f(x[H["f_sel"]])} | {x[H["ratios"]]} | {g(x[H["KBeam"]])} | {f(x[H["DAQ_eff"]])} | {x[H["base"]]} | '
                 f'{g(x[H["N_K"]])} | {g(x[H["N_K_sel"]])} |')
    L += ['', '</details>', '']
    open(path, 'w').write('\n'.join(L))


if __name__ == '__main__':
    main()
