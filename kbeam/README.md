# K⁻ beam normalization

True-K fraction f_K and BLC beam-track efficiency ε_BLC of the K-beam trigger, for

    N_K = (K-Beam scaler) · (DAQ-Eff) · f_K        N_K^sel = (K-Beam scaler) · (DAQ-Eff) · f_sel

Definitions, values and systematics: [wiki K-Beam-Normalization](https://github.com/haeing/e72-calibration/wiki/K-Beam-Normalization).

ε_BLC depends on the BLC parameters. The tables are made from the K18Tracking outputs with the per-run DCTDC and
per-beam-time XT of [`blc/`](../blc/README.md) (`JPARC2025Nov_root/blc/k18/`). Against the earlier outputs
(`JPARC2025Nov_root/kbeam/`, run03773 BLC parameters) f_K is unchanged, ε_BLC is ×1.016–1.042 per run (median ×1.023)
and the E72Physics N_K^sel sums are ×1.020–1.036.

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

## K-beam count per run (`kbeam-run-table.py`)

Counts the K-beam-trigger events of every run of the kbeam K18Tracking production
(`JPARC2025Nov_root/blc/k18/`, flags `kbeamK`, `kbeamTrack`, `kbeamInBac`, `kbeamSel`) and gives f_K, ε_BLC, the BAC
selection and N_K = base × f_K, N_K^sel = base × f_sel (`kbeamSel`), with the scaler K-Beam and DAQ-Eff of each run. Base: Nov 2025 scaler K-Beam ×
DAQ-Eff (`param-e72/tables/scaler.tsv`); 2026 TRIG-D-PS events × 600 (× 8 for 4323, 4325). Runs before 2454 and runs
without K-beam trigger events take the ratios averaged over the period; 2026 runs without K-beam trigger events
(only TRIG-A-PS recorded) have no N_K.

```
python3 kbeam-run-table.py result/kbeam_runs [--recount] [--wiki ../../e72-calibration.wiki/K-Beam-Run-Table.md]
```

- `result/kbeam_runs.tsv` (per run), `result/kbeam_runs_summary.tsv` (per beam time, momentum, target),
  `result/kbeam_runs.txt` (both, readable), `result/kbeam_runs_counts.tsv` (cached counts; `--recount` redoes them);
  the two tables are copied to `param-e72/tables/kbeam.tsv` and `kbeam_summary.tsv`
- wiki page [K-Beam-Run-Table](https://github.com/haeing/e72-calibration/wiki/K-Beam-Run-Table) (`--wiki`)

## In-time BAC TDC peak per run (`bac-intime-peak.py`)

Checks that the USER `BAC_TDC` window 700066-718849 ch (offline BAC veto of the K-beam selection,
`kbeamBacHit` in K18Tracking) covers the in-time BAC peak in every run. Sample: TRIG-C (trig_pat 18,
no BAC veto in the trigger) events with a pion-timed BHT x BH2 pair (|btofAll| < 0.7 ns, BH2 MeanTime
in T0_Time) and no true K; Gaussian fit around the maximum of the BAC TDC (channel with TDC).

```
python3 bac-intime-peak.py result/bac_intime_peak            # K18Tracking files of hodo-btof/runs.tsv
python3 bac-intime-peak.py result/bac_intime_peak --replot   # PDF only, from .tsv and .root
```

- `result/bac_intime_peak.tsv`: run, momentum, run list, hits in the window, mean, mean error, sigma [ch]
  (nan: 30 hits or fewer, or failed fit)
- `result/bac_intime_peak.root`: BAC TDC histogram (`bacNNNNN`) and fit (`fitNNNNN`) of each run
- `result/bac_intime_peak.pdf`: page 1 mean +- sigma vs run with the BAC_TDC window, page 2 sigma vs run
  (run axis and momentum shading as `hodo-btof/result/btof_runs.pdf`), then the histogram and fit of
  each run, nine runs per page (Nov 2025 pages 3-31, Apr 2026 pages 31-32, Nov 2026 pages 32-36)
- 306 runs, 259 fitted: mean 710.3k-713.5k ch, sigma about 1.4k-1.6k ch in Nov 2025, Apr 2026 and
  Nov 2026; every fitted mean is inside the window (a few low-statistics 735_2/735_3 runs have
  sigma up to 3.6k ch). Runs without a fit have no or few TRIG-C pion events.
