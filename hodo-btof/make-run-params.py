#!/usr/bin/env python3
"""Per-run BHT time offsets (BH2 is the reference and is not changed).

  shift(run, seg) = S(period, seg) + c(run)
    S(period, seg): bht-offset.cc of the period (kaon peak of each BHT segment
                    to the common kaon peak, plus the period TRIG-C pion shift)
    c(run)        : kaon peak of the run after S (btof-runcheck.cc) to
                    D(period), so that the pion is at 0:  c = D - K_run
    D(period)     : kaon - TRIG-C pion of the period, mean over its runs with a
                    TRIG-C pion error < 0.05 ns (at least 3 runs); otherwise the
                    value of the beam momentum.
  A run without a kaon peak takes c of the nearest run of the same period.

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
RUNS = '/home/had/haein/work/git/tpc-calib/physics-runs/runs.tsv'
DATA = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root'
RANGES = ['2263_2287', '2290_2388', '2408_2441', '2448_2468', '2485_2546',
          '2580_2596', '2599_2634', '2647_2655', '2680_2806', '3748_3782']
D_MOM = {'715': -5.45, '735': -5.16, '755': -4.92}  # fallback kaon - pion [ns]
# periods without their own bht-offset.cc result use this period's S
S_FROM = {'E72Physics_715_2': 'E72Physics_715_1'}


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
    return {'k': v[12], 'pi_b': v[5], 'pi': v[14], 'pi_err': v[15],
            'npi': v[17]}


def main():
    tag, offdir, chkdir, out = sys.argv[1:5]
    prm_in = sys.argv[5] if len(sys.argv) > 5 else f'{A}/param/HDPRM/HodoParam_tpchit_test'
    phc = sys.argv[6] if len(sys.argv) > 6 else None
    meta = {}
    for r in csv.DictReader(open(RUNS), delimiter='\t'):
        meta[int(r['run'])] = r
    prm_lines = open(prm_in).read().split('\n')
    rows = []
    by_period = {}
    for run in sorted(meta):
        by_period.setdefault(meta[run]['list'], []).append(run)
    head = open(f'{A}/runmanager/runlist/btofcheck-physics.yml').read().split('RUN:')[0]
    head = head.replace(f'{DATA}/btofcheck', f'{DATA}/btofcheck-{tag}')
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
        cval = {r: D - c['k'] for r, c in chk.items() if c['k'] < -1}
        for r in runs:
            if r in cval:
                c = cval[r]; how = 'kaon'
            elif cval:
                near = min(cval, key=lambda x: abs(x - r))
                c = cval[near]; how = f'from {near}'
            else:
                skipped.append((r, period, 'no kaon peak in the period'))
                continue
            shift = {s: S.get(s, 0.) + c for s in range(63)}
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
            base = f'{A}/param/conf/analyzer_e72_calib_{conf_range(r)}_r2.conf'
            conf = f'analyzer_e72_{tag}_run{r:05d}.conf'
            txt = re.sub(r'^(HDPRM:\s*).*$', r'\g<1>../HDPRM/' + name,
                         open(base).read(), flags=re.M)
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
    os.makedirs(f'{DATA}/btofcheck-{tag}/fig', exist_ok=True)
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
