#!/usr/bin/env python3
# One HodoParam per run and one HodoPHCParam per beam time for param-e72, merged from the final hodoscope
# calibrations of e72-calibration:
#   BHT (CId 1) time offsets per run:  hodo-btof, analyzer param/HDPRM/HodoParam_btof_run0NNNN
#                                      (= HodoParam_tpchit_test with the BHT rows of the run)
#   BH2 (CId 3): reference, rows of HodoParam_tpchit_test (unchanged by hodo-btof)
#   BAC (CId 4): rows of HodoParam_tpchit_test; the BAC timing of the analysis is the USER BAC_TDC window
#                (kbeam/bac-intime-peak.py checks it per run)
#   HTOF (CId 5) ADC pedestal, MIP and TDC offset per beam time: hodo-htof/result/HodoParam_htof_<tag>
#   other detectors: rows of HodoParam_tpchit_test
#   runs without a hodo-btof file (HS-off FTOF 2581-2592 and HTOF calibration 2594-2596 runs):
#   HodoParam_tpchit_test + HTOF of the beam time
#   PHC: hodo-btof/result/walk/HodoPHCParam_bh2walk (BHT and BH2 walk) with the HTOF rows replaced by
#        hodo-htof/result/HodoPHCParam_htof_<tag> (U, D, S)
# Output: <param-e72>/files/HDPRM/HodoParam_e72_run0NNNN (all runs of tables/runs.tsv),
#         <param-e72>/files/HDPHC/HodoPHCParam_e72_run<first>_<last> (run ranges of the CMAP files)
#   python3 make-hodo-run-params.py [--dry]
import os, sys

GIT = '/home/had/haein/work/git/e72-calibration'
ANA = '/home/had/haein/work/e72/ana/e72/param'
PE = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/param-e72'
BASE = f'{ANA}/HDPRM/HodoParam_tpchit_test'
BTOF = f'{ANA}/HDPRM/HodoParam_btof_run%05d'
WALK = f'{GIT}/hodo-btof/result/walk/HodoPHCParam_bh2walk'
HTAG = {'2025Nov': 'nov2025', '2026Apr': 'apr2026', '2026Nov': 'nov2026'}
# PHC file names: run ranges of the CMAP files of the beam times
PRANGE = {'2025Nov': 'run01916_03044', '2026Apr': 'run03642_04112', '2026Nov': 'run04292_05000'}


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
    htof = {t: rows(f'{GIT}/hodo-htof/result/HodoParam_htof_{t}', 5) for t in HTAG.values()}
    phc = {t: rows(f'{GIT}/hodo-htof/result/HodoPHCParam_htof_{t}', 5) for t in HTAG.values()}
    for t in HTAG.values():
        assert len(htof[t]) == 204 and len(phc[t]) == 102, t
    os.makedirs(f'{PE}/files/HDPRM', exist_ok=True); os.makedirs(f'{PE}/files/HDPHC', exist_ok=True)
    nb = 0; nobtof = []
    for r, bt in runs:
        t = HTAG[bt]; src = BTOF % r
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
    for bt, t in HTAG.items():
        out = replace_cid(open(WALK).read().splitlines(True), 5, phc[t])
        if not dry:
            with open(f'{PE}/files/HDPHC/HodoPHCParam_e72_{PRANGE[bt]}', 'w') as o:
                o.write(f'# HodoPHCParam {bt} (make-hodo-run-params.py): BHT/BH2 HodoPHCParam_bh2walk, HTOF HodoPHCParam_htof_{t}\n')
                o.writelines(out)
    print(f'{len(runs)} runs: {nb} with the hodo-btof BHT offsets, {len(nobtof)} with HodoParam_tpchit_test BHT: '
          + ' '.join(map(str, nobtof)))


if __name__ == '__main__':
    main()
