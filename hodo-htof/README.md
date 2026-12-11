# HTOF calibration per beam time (`htof-param.py`)

HodoParam rows of HTOF (CId 5): ADC pedestal and MIP, TDC offset of U, D and S of the 34 segments,
for Nov 2025, Apr 2026 and Nov 2026. HTOF is the main trigger (TRIG-A = HTOF Mp2, TRIG-B = HTOF forward),
and before this the production HodoParams (`HodoParam_btof_run*`) carried dummy HTOF rows
(pedestal 0, gain 1, TDC offset 1); only `HodoParam_0` (2025 Nov online) had values.

Input per physics run: `bin/Hodoscope` output and `bin/DstTPCHelixHTOF` output, both in
`/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/htof-calib/` (also the Hodoscope files of the HTOF
calibration runs 2594-2596, 2599, 2601-2604, 2606, 2607; Hodoscope with runlists `runmanager/runlist/htof-hodo*.yml`).
DstTPCHelixHTOF: helix of the K18 helix DST
extrapolated to HTOF; DSTs: Nov 2026 `production-final`, Nov 2025 / Apr 2026 `production-r0` where present,
otherwise older iterations; the segment matching does not depend on the TPC iteration).
Conf `analyzer_e72_htofcalib_run0NNNN.conf` = btof conf of the run with the HTOF rows of `HodoParam_0`.

- pedestal: Gaussian fit of the core (+-1.5 sigma) of the ADC of events without a TDC hit in the channel
- pion sample (MIP): HTOF-matched tracks (cluster within -3..30 ns of time0 on the extrapolated or an
  adjacent segment, segment with an HTOF hit), not beam and not accidental, 0.3 < p < 0.8 GeV/c, TPC dE/dx
  within -2 to +1.5 sigma of the pion band fitted in the data of the beam time
  (`result/dedx_pion_band_<tag>.json`, from `tpc-calib/htof-adc/dedx-pion-band.py`; the analyzer PID word 1
  expects the band at the wrong dE/dx scale and is not used); figures `htof-pion-sel.py`
  (`result/htof_pion_sel_<tag>.pdf`, also the first pages of `htof_param_<tag>.pdf`)
- MIP: ADC of the pion sample at the matched segment, path-length corrected with the pedestal of the run
  ((ADC - ped_run) |cos incidence|, ped_run fitted on the first 30000 events of the run), maximum of a Landau fit
  around the peak. The pedestal of many Nov 2026 channels is 20-50 ch above the HodoParam_0 one (and of 28U, 29U
  ~37 ch lower from run 4541): a correction with a wrong pedestal biases the MIP by about (pedestal difference) x cos
- Nov 2026 is split at run 4541 (start of run list N26_735_5): from 4541 the U/D MIP are ~7% higher, the pedestals
  ~6 ch lower (28U, 29U ~37 ch), and the TDC offsets of some channels differ by up to ~1 ns (8U/D, 10D, 31U).
  Tags `nov2026-04292_04540` (32 runs) and `nov2026-04541_05000` (6 runs: 4579 4580 4581 4584 4586 4587; fits
  deviating by more than 25% from `nov2026-04292_04540` x the overall scale are replaced: 3D, 4U); `nov2026` = all
  38 runs together. Histograms and hit trees of a `<base>-<range>` tag are those of `<base>`
- dE = (ADC - p0) / (p1 - p0) (p0 pedestal, p1 MIP); time = (TDC - p0) x (-0.0009765625 ns/ch)

## Time: TDC offset and time walk (`htof-time.py`)

Run after `htof-param.py` (it needs the pedestal and MIP for dE, and replaces the TDC rows of
`HodoParam_htof_<tag>`; rerun it whenever `htof-param.py` is rerun). All HTOF hits, no track selection,
time relative to the BH2 time0 of the event (time0 + time0_seg_corr of DstTPCHelixHTOF), which removes the
trigger timing. Without this the raw TDC peak of one channel is 1-2.3 ns wide: the hit position along the
slab moves t_U and t_D by up to +-6 ns in opposite directions, and the pulse height adds the walk.

- hits: first TDC hit in USER `HTOF_TDC` (S: 680000-712000), U and D both for the mean time
  MT = (t_U + t_D) / 2; up to 4000 hits per segment and run (`<data>/time/<tag>/run0NNNN.root`)
- walk: MT - time0 = T + (w_U(dE_U) + w_D(dE_D)) / 2 with w(x) = a / sqrt(x) - a (zero at 1 MIP), w_U and w_D
  fitted alternately to the fast peak (Gaussian core) of MT - time0 in dE slices, 0.3-4 MIP; S: t_S - time0
  against dE_S. HodoPHCParam Type 1: ctime = time - p0 / sqrt(|dE - p1|) + p2 with p0 = a, p1 = 0, p2 = a
- U - D: walk-corrected t_U - t_D at ln(dE_U / dE_D) = 0 (slab centre) is delta
- offsets: U = T - Tref + delta / 2, D = T - Tref - delta / 2, S = T_S - Tref (in ns, p0 = shift / gain), so
  that the walk-corrected MT - time0 of a MIP is Tref in every segment and U = D at the slab centre;
  Tref = 0.139 ns = median over the Nov 2025 segments of MT - time0 with the HodoParam_0 offsets (the
  HodoParam_0 time convention, now relative to BH2), the same Tref for all beam times
- resolution (walk-corrected MT - time0, Gaussian core): median 0.49 / 0.52 / 0.51 ns (Nov 2025 / Apr 2026 /
  Nov 2026), 0.24-1.1 ns over the segments, the same in single runs (not a run-to-run drift: the per-run
  peak moves by <= 0.1 ns; segment 30 is 0.4-0.8 ns earlier in 2284-2383); S about 1.0 ns. All hits are used,
  so the side segments include slow particles in the core.

```
D=/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/htof-calib
python3 htof-param.py fill nov2025 $D 2450                               # one run (batch job per run)
python3 htof-param.py nov2025 "Nov 2025" $D 2450 2451 ... --nofill      # fits from the histograms; determines C
python3 htof-param.py apr2026 "Apr 2026" $D 3772 3775 3776 3777 --c -259 --ref nov2025 --nofill
python3 htof-param.py nov2026 "Nov 2026" $D 4328 4362 4413 ... --c -259 --ref nov2025 --nofill
python3 htof-param.py nov2026-04292_04540 "Nov 2026, runs 4292-4540" $D 4328 ... 4462 --c -259 --ref nov2025 --nofill
python3 htof-param.py nov2026-04541_05000 "Nov 2026, runs 4541-5000" $D 4579 ... 4587 --c -259 \
        --ref nov2026-04292_04540 --maxdev 0.25 --nofill
python3 htof-pion-sel.py nov2026 "Nov 2026" $D 4328 4362 ...            # pion-sample figures
python3 htof-time.py fill nov2025 $D 2450                                # hit tree of one run
python3 htof-time.py nov2025 "Nov 2025" $D 2450 2451 ... --tref 0.139    # without --tref: determines Tref
python3 htof-time.py nov2026 "Nov 2026" $D 4328 4362 ... --tref 0.139    # and the two nov2026-<range> tags
```

Runs (`result/hist/<tag>/`, list and status in `htof-runlist.txt`): Nov 2025 58, Apr 2026 4
(3772 3775 3776 3777), Nov 2026 38 (32 + 6).

Output in `result/`:
- `HodoParam_htof_<tag>`: the 204 HTOF rows (analyzer format); ADC rows from `htof-param.py`, TDC rows from
  `htof-time.py`
- `HodoPHCParam_htof_<tag>`: HTOF time walk rows (Type 1, U D S); for the analyzer they have to replace the
  zero HTOF rows of the PHC file of the conf (e.g. `HodoPHCParam_bh2walk`)
- `htof_time_<tag>.tsv`, `htof_time_<tag>.pdf`: per channel T, sigma, delta, walk a, new and HodoParam_0
  offset; pages: resolution, delta, T and walk vs segment, then per segment MT - time0 vs dE_U and dE_D with
  the walk fit, the corrected MT - time0, t_U - t_D vs ln(dE_U / dE_D) and at the centre, S walk and S time
- `htof_param_<tag>.tsv`: fitted values per channel next to HodoParam_0, number of matched pions (its TDC
  columns are the plain raw-TDC peak of the pion sample, superseded by `htof_time_<tag>.tsv`)
- `htof_param_<tag>_runs.tsv`: per run, median over U/D channels of MIP(run)/MIP(beam time), TDC peak
  shift, and BH2 raw TDC peak shift [ns]
- `htof_param_<tag>.pdf`: pedestal, MIP - pedestal and TDC offset vs segment (this fit vs HodoParam_0);
  raw TDC peaks vs the HTOF_TDC window; MIP and TDC peak of each run (TDC with BH2 and HTOF - BH2);
  then one page per segment with the 9 fits (U, D, S x pedestal, MIP, TDC)
- `hist/<tag>/run0NNNN.root`: histograms per run (not tracked)
