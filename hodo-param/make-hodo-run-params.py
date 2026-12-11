#!/usr/bin/env python3
# One HodoParam per run and one HodoPHCParam per beam time for param-e72, merged from the final hodoscope
# calibrations of e72-calibration:
#   BHT (CId 1) time offsets per run:  hodo-btof, analyzer param/HDPRM/HodoParam_btof_run0NNNN
#                                      (= HodoParam_tpchit_test with the BHT rows of the run)
#   BH2 (CId 3): reference, rows of HodoParam_tpchit_test (unchanged by hodo-btof)
#   BAC (CId 4): rows of HodoParam_tpchit_test; the BAC timing of the analysis is the USER BAC_TDC window
#                (kbeam/bac-intime-peak.py checks it per run)
#   HTOF (CId 5) ADC pedestal, MIP and TDC offset per beam time (Nov 2026 split at run 4541):
#                hodo-htof/result/HodoParam_htof_<tag>
#   other detectors: rows of HodoParam_tpchit_test
#   runs without a hodo-btof file (HS-off FTOF 2581-2592 and HTOF calibration 2594-2596 runs):
#   HodoParam_tpchit_test + HTOF of the beam time
#   PHC: hodo-btof/result/walk/HodoPHCParam_bh2walk (BHT and BH2 walk) with the HTOF rows replaced by
#        hodo-htof/result/HodoPHCParam_htof_<tag> (U, D, S)
# Output: <param-e72>/files/HDPRM/HodoParam_e72_run0NNNN (all runs of tables/runs.tsv),
#         <param-e72>/files/HDPHC/HodoPHCParam_e72_run<first>_<last> (run ranges of the CMAP files; Nov 2026
#         in two parts, 4292-4540 and 4541-5000, as the HTOF calibration)
#   python3 make-hodo-run-params.py [--dry]
import os, sys

GIT = '/home/had/haein/work/git/e72-calibration'
ANA = '/home/had/haein/work/e72/ana/e72/param'
PE = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/param-e72'
BASE = f'{ANA}/HDPRM/HodoParam_tpchit_test'
BTOF = f'{ANA}/HDPRM/HodoParam_btof_run%05d'
WALK = f'{GIT}/hodo-btof/result/walk/HodoPHCParam_bh2walk'
# HTOF tag and PHC file name per beam time and run range (first run, last run, tag, PHC name): run ranges of the
# CMAP files, Nov 2026 split at 4541 (gain, pedestal and TDC offset change, hodo-htof/README.md)
RANGES = {'2025Nov': [(1916, 3044, 'nov2025', 'run01916_03044')],
          '2026Apr': [(3642, 4112, 'apr2026', 'run03642_04112')],
          '2026Nov': [(4292, 4540, 'nov2026-04292_04540', 'run04292_04540'),
                      (4541, 5000, 'nov2026-04541_05000', 'run04541_05000')]}


def rng(bt, r):
    x = [a for a in RANGES[bt] if a[0] <= r <= a[1]]
    assert len(x) == 1, (bt, r)
    return x[0]


def rows(path, cid):
    return [l for l in open(path) if l.split()[:1] == [str(cid)]]


def replace_cid(lines, cid, new):
    # put the new rows of detector cid in place of the old ones (same position in the file)
    out, done = [], False
    for l in lines:
        if l.split()[:1] == [str(cid)]:
            if not done:
                out += new; done = True
            continue
        out.append(l)
    if not done:
        out += new
    return out


def main():
    dry = '--dry' in sys.argv
    runs = []
    for l in open(f'{PE}/tables/runs.tsv'):
        x = l.rstrip('\n').split('\t')
        if x[0].isdigit():
            runs.append((int(x[0]), x[1]))
    tags = [a[2] for v in RANGES.values() for a in v]
    htof = {t: rows(f'{GIT}/hodo-htof/result/HodoParam_htof_{t}', 5) for t in tags}
    phc = {t: rows(f'{GIT}/hodo-htof/result/HodoPHCParam_htof_{t}', 5) for t in tags}
    for t in tags:
        assert len(htof[t]) == 204 and len(phc[t]) == 102, t
    os.makedirs(f'{PE}/files/HDPRM', exist_ok=True); os.makedirs(f'{PE}/files/HDPHC', exist_ok=True)
    nb = 0; nobtof = []
    for r, bt in runs:
        t = rng(bt, r)[2]; src = BTOF % r
        if not os.path.exists(src):
            src = BASE; nobtof.append(r)
        else:
            nb += 1
        lines = open(src).read().splitlines(True)
        out = replace_cid(lines, 5, htof[t])
        head = (f'# HodoParam of run {r} (e72-calibration/hodo-param/make-hodo-run-params.py): '
                f'BHT {os.path.basename(src)}, HTOF hodo-htof HodoParam_htof_{t}, others HodoParam_tpchit_test\n')
        if not dry:
            with open(f'{PE}/files/HDPRM/HodoParam_e72_run{r:05d}', 'w') as o:
                o.write(head); o.writelines(out)
    for bt, a, b, t, name in [(bt,) + x for bt, v in RANGES.items() for x in v]:
        out = replace_cid(open(WALK).read().splitlines(True), 5, phc[t])
        if not dry:
            with open(f'{PE}/files/HDPHC/HodoPHCParam_e72_{name}', 'w') as o:
                o.write(f'# HodoPHCParam {bt} runs {a}-{b} (make-hodo-run-params.py): BHT/BH2 HodoPHCParam_bh2walk, '
                        f'HTOF HodoPHCParam_htof_{t}\n')
                o.writelines(out)
    print(f'{len(runs)} runs: {nb} with the hodo-btof BHT offsets, {len(nobtof)} with HodoParam_tpchit_test BHT: '
          + ' '.join(map(str, nobtof)))


if __name__ == '__main__':
    main()
