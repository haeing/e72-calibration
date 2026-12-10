#!/usr/bin/env python3
"""Per-run BHT time offsets (BH2 is the reference and is not changed).

  shift(run, seg) = P(period) + S(period, seg) + c(run)
    P(period)     : coarse BHT shift of a period whose BHT timing is far off
                    (735_8: -2.8 ns); its BtofCheck is run with it, so S and c
                    are measured after P
    S(period, seg): bht-offset.cc of the period (kaon peak of each BHT segment
                    to the common kaon peak, plus the period TRIG-C pion shift)
    c(run)        : kaon peak of the run after S (btof-runcheck.cc) to
                    D(period), so that the pion is at 0:  c = D - K_run
    D(period)     : kaon - TRIG-C pion of the period, mean over its runs with a
                    TRIG-C pion error < 0.05 ns (at least 3 runs); otherwise the
                    value of the beam momentum.
  A run without a kaon peak (or with a kaon peak wider than 0.5 ns) takes c of
  the nearest run of the same period.

Writes, for each run:
  <analyzer>/param/HDPRM/HodoParam_<tag>_run0NNNN   (BHT TDC p0 -> p0 - shift/p1)
  <analyzer>/param/conf/analyzer_e72_<tag>_run0NNNN.conf (the run's r2 conf with
                                                         HDPRM replaced)
  <analyzer>/runmanager/runlist/btofcheck-<tag>.yml
  <out>/run_offsets_<tag>.tsv (run, period, D, K_run, c, pion before/after)

Usage: make-run-params.py <tag> <offsetDir> <checkDir> <out> [prmIn] [hdphc]
  hdphc: HDPHC file name in param/HDPHC to put in the confs (default: that
         of the r2 conf)
"""
import csv, glob, os, re, statistics, sys

A = '/home/had/haein/work/e72/ana/e72'
# run table (run, mom, list) of all beam times; runs of periods without offsets are skipped
RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'runs.tsv')
# suffix of the runlist, run table and output directory names (another run set)
DATA = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/hodo-btof'
RANGES = ['2263_2287', '2290_2388', '2408_2441', '2448_2468', '2485_2546',
          '2580_2596', '2599_2634', '2647_2655', '2680_2806', '3748_3782']
# Nov 2026 beam time: base confs (r0)
RANGES_N26 = ['4292_4372', '4405_4537', '4541_4626']
D_MOM = {'715': -5.45, '735': -5.135, '755': -4.92}  # fallback kaon - pion [ns]
# periods whose TRIG-C pions are biased: before run 2373 (trigger setting
# changed, TRIG-D added) the TRIG-C pion is 0.1 ns late, while the K18 beam
# momentum is the same; D of the beam momentum is used (735: mean of 735_4,
# 735_5, 735_6 and 735_8)
D_FIX = {'E72Physics_735_1': -5.135, 'E72Physics_735_2': -5.135,
         'E72Physics_735_3': -5.135}
# periods without their own bht-offset.cc result use this period's S
S_FROM = {'E72Physics_715_2': 'E72Physics_715_1'}
# coarse BHT shift [ns] (HDPRM HodoParam_btofpre_<period>)
PRE = {'E72Physics_735_8': -2.8,
       # Nov 2026 beam time (HodoParam_btofpre_n26)
       'N26_735_1': -2.95, 'N26_735_2': -2.95, 'N26_735_3': -2.95,
       'N26_735_4': -2.95, 'N26_735_5': -2.95}


def channel_map(run):
    # channel map of the beam time (the base confs all have the Apr 2026 one;
    # HTOF ADC channels differ, BHT and BH2 do not)
    if run <= 2900:
        return 'channel_map_e72_run01916_03044.xml'
    if run <= 3800:
        return 'channel_map_e72_run03642_04112.xml'
    return 'channel_map_e72_run04292_05000.xml'


def base_conf(run):
    r = conf_range(run)
    if r:
        return f'analyzer_e72_calib_{r}_r2.conf'
    for r in RANGES_N26:
        a, b = map(int, r.split('_'))
        if a <= run <= b:
            return f'analyzer_e72_calib_{r}.conf'
    return None


def conf_range(run):
    for r in RANGES:
        a, b = map(int, r.split('_'))
        if r == '2448_2468':
            a = 2447
        if a <= run <= b:
            return r
    return None


def read_offset(path):
    s = {}
    for line in open(path):
        if line.startswith('#'):
            continue
        t = line.split()
        s[int(t[0])] = float(t[3])
    return s


def read_check(path):
    t = open(path).read().split()
    v = [float(x) for x in t[1:]]
    # before: v[0:9], after: v[9:18] = mean rms n kAll kSig pi piErr piSig nPi
    return {'k': v[12], 'k_sig': v[13], 'pi_b': v[5], 'pi': v[14], 'pi_err': v[15],
            'npi': v[17]}


def main():
    tag, offdir, chkdir, out = sys.argv[1:5]
    prm_in = sys.argv[5] if len(sys.argv) > 5 else f'{A}/param/HDPRM/HodoParam_tpchit_test'
    phc = sys.argv[6] if len(sys.argv) > 6 else None
    meta = {}
    for r in csv.DictReader((l for l in open(RUNS) if not l.startswith('#')), delimiter='\t'):
        meta[int(r['run'])] = r
    prm_lines = open(prm_in).read().split('\n')
    rows = []
    by_period = {}
    for run in sorted(meta):
        by_period.setdefault(meta[run]['list'], []).append(run)
    head = open(f'{A}/runmanager/runlist/btofcheck-physics.yml').read().split('RUN:')[0]
    # the BtofCheck outputs with the final parameters go straight into DATA
    head = re.sub(r'(?m)^(  (root|fig):\s+).*$', lambda m: m.group(1) + DATA, head)
    yml = [head + f'# per-run BHT offsets ({tag}), BH2 not changed\nRUN:\n']
    skipped = []
    for period, runs in by_period.items():
        src = S_FROM.get(period, period)
        opath = f'{offdir}/{src}.txt'
        if not os.path.exists(opath):
            skipped += [(r, period, 'no period offsets') for r in runs]
            continue
        S = read_offset(opath)
        mom = meta[runs[0]]['mom']
        chk = {}
        for r in runs:
            p = f'{chkdir}/run{r:05d}.chk'
            if os.path.exists(p):
                chk[r] = read_check(p)
        good = [c['k'] - c['pi'] for c in chk.values()
                if c['k'] < -1 and c['pi'] > -50 and c['pi_err'] < 0.05]
        D = statistics.mean(good) if len(good) >= 3 else D_MOM[mom]
        D = D_FIX.get(period, D)
        # a kaon peak much wider than 0.25 ns is a failed fit (few kaons in the tree)
        cval = {r: D - c['k'] for r, c in chk.items() if c['k'] < -1 and c['k_sig'] < 0.5}
        for r in runs:
            if r in cval:
                c = cval[r]; how = 'kaon'
            elif cval:
                near = min(cval, key=lambda x: abs(x - r))
                c = cval[near]; how = f'from {near}'
            else:
                skipped.append((r, period, 'no kaon peak in the period'))
                continue
            shift = {s: PRE.get(period, 0.) + S.get(s, 0.) + c for s in range(63)}
            name = f'HodoParam_{tag}_run{r:05d}'
            with open(f'{A}/param/HDPRM/{name}', 'w') as o:
                for line in prm_lines:
                    t = line.split()
                    if (len(t) == 7 and not line.startswith('#') and t[0] == '1'
                            and t[3] == '1' and t[4] in ('0', '1')):
                        seg = int(t[2]); p0 = float(t[5]); p1 = float(t[6])
                        line = '%s\t%s\t%s\t%s\t%s\t%.10g\t%.10g' % (
                            t[0], t[1], t[2], t[3], t[4], p0 - shift[seg]/p1, p1)
                    o.write(line + '\n')
            base = f'{A}/param/conf/{base_conf(r)}'
            conf = f'analyzer_e72_{tag}_run{r:05d}.conf'
            txt = re.sub(r'^(HDPRM:\s*).*$', r'\g<1>../HDPRM/' + name,
                         open(base).read(), flags=re.M)
            txt = re.sub(r'^(CMAP:\s*).*$', r'\g<1>../CMAP/' + channel_map(r), txt, flags=re.M)
            # K-beam selection window of the beam momentum (UserK18Tracking kbeam* branches)
            txt = re.sub(r'^(USER:\s*).*$', r'\g<1>../USER/UserParam_e72_kbeam_' + mom, txt, flags=re.M)
            if phc:
                txt = re.sub(r'^(HDPHC:\s*).*$', r'\g<1>../HDPHC/' + phc, txt, flags=re.M)
            open(f'{A}/param/conf/{conf}', 'w').write(txt)
            yml.append(f'  {r}: # {period}\n    conf: ./param/conf/{conf}\n')
            ck = chk.get(r)
            rows.append((r, period, D, ck['k'] if ck else float('nan'), c, how,
                         ck['pi'] if ck else float('nan'),
                         (ck['pi'] + c) if ck and ck['pi'] > -50 else float('nan'),
                         ck['pi_err'] if ck else float('nan')))
    open(f'{A}/runmanager/runlist/btofcheck-{tag}.yml', 'w').write(''.join(yml))
    with open(f'{out}/run_offsets_{tag}.tsv', 'w') as o:
        o.write('#run\tperiod\tD(K-pi)\tK_run(after period S)\tc(run)\thow\t'
                'piC(after S)\tpiC(after S+c)\tpiCErr\n')
        for r in rows:
            o.write('%d\t%s\t%.4f\t%.4f\t%.4f\t%s\t%.4f\t%.4f\t%.4f\n' % r)
        for r, p, why in skipped:
            o.write(f'#skipped\t{r}\t{p}\t{why}\n')
    print(len(rows), 'runs written,', len(skipped), 'skipped')
    for p in sorted(set(x[1] for x in skipped)):
        print('  skipped', p, sum(1 for x in skipped if x[1] == p))


if __name__ == '__main__':
    main()
