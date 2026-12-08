# K⁻ beam normalization

True-K fraction f_K and BLC beam-track efficiency ε_BLC of the K-beam trigger, for

    N_K = (K-Beam scaler) · (DAQ-Eff) · f_K        N_K^trk = N_K · ε_BLC

Definitions, values and systematics: [wiki K-Beam-Normalization](https://github.com/haeing/e72-calibration/wiki/K-Beam-Normalization).

- `kbeam-norm-factors.cc`: f_K, ε_BLC and f_K·ε_BLC from one K18Tracking ROOT file
  (K window 3, 4, 6 σ around the K btof peak fitted in that run; BLC track matched to the
  K-timed BH2 segment within |dx| < 8, 12, 20 mm, 12 mm nominal; previous tight selection
  for comparison)
- `result/run<run>.pdf`: figures (third argument; drawn as EPS and joined with ghostscript `gs`):
  btof with the K fit and the 4σ window; dx of the BLC track nearest to the K-timed BH2 segment
  center with the 8 / 12 / 20 mm windows; number of BLC tracks per true K
- `kbeam-selection-fig.cc`: figures of the selection for one or more runs (files chained), one square
  PDF each, no title (Times font): BH2 MeanTime with the T0_Time window, btof with the K Gaussian fit and
  the 4σ K window, BLC dx at BH2 for true K with the 12 mm window
- `result/run02454_sel_{bh2time,btof,dx}.pdf`, `result/run02454_sel.txt`: these figures and numbers for
  run 2454 with the final per-run BHT offsets and BH2 walk (`analyzer_e72_btof_run02454.conf`):
  K peak −5.151 ns, σ 0.222 ns, f_K 0.8891, ε_BLC 0.9317
- `result/run<run>.txt`: output for run 2448 (K-beam trigger = TRIG-A-PS, TriggerFlag seg 16)
  and run 2454 (TRIG-D-PS, seg 19)

Input: `bin/K18Tracking` of the analyzer with `usr/UserK18Tracking.cc` (branches `trig_pat`, `btofAll`,
`btofBh2Seg`, `btofBh2MeanTime`, `rkStatusBeam`, `xBh2`, `yBh2`, `ntK18`, `bh2Match`, `nhBh2Good`), files in
`/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/beamcount_rawtdc/`.

BH2 segment centers come from `BH2SegCenter` in the analyzer `include/DetectorID.hh` (also used by
`usr/UserK18Tracking.cc`), so add the analyzer include directory:

```
root -l -b -q -e 'gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")' \
  -e ".L kbeam-norm-factors.cc+" -e "kbeam_norm_factors(\"run02448_K18Tracking.root\",16,\"result/run02448.pdf\")"
```
