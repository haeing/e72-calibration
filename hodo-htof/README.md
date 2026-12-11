# HTOF calibration per beam time

HTOF (CId 5) HodoParam (ADC pedestal and MIP, TDC offset) and HodoPHCParam (time walk) of U, D and S of the 34
segments, from physics runs: `bin/Hodoscope` and `bin/DstTPCHelixHTOF` (K18 helix DST extrapolated to HTOF)
outputs in `JPARC2025Nov_root/htof-calib/`. Merged into the per-run params of param-e72 by
`hodo-param/make-hodo-run-params.py`.

Tags (`htof-runlist.txt`): `nov2025` (58 runs), `apr2026` (4), `nov2026-04292_04540` (32), `nov2026-04541_05000` (6).
Nov 2026 is split at 4541 (start of run list N26_735_5): from there the MIP is ~7% higher, the pedestals ~6 ch
lower (28U, 29U ~37 ch) and some TDC offsets differ by up to 1 ns (8U/D, 10D, 31U). Histograms, hit trees and the
pion band of a `<base>-<range>` tag are those of `<base>`.

## ADC: `htof-param.py`

- pedestal: Gaussian core (+-1.5 sigma) of the ADC of events without a TDC hit in the channel
- pion sample: HTOF-matched tracks, not beam / accidental, 0.3 < p < 0.8 GeV/c, TPC dE/dx within -2..+1.5 sigma
  of the pion band of the beam time (`result/dedx_pion_band_<base>.json`, from `tpc-calib/htof-adc`);
  figures `htof-pion-sel.py` (`result/htof_pion_sel_<base>.pdf`)
- MIP: maximum of a Landau fit of (ADC - ped_run) |cos incidence| of the pion sample, ped_run = pedestal of the
  first 30000 events of the run (in Nov 2026 up to ~50 ch away from the HodoParam_0 pedestal)
- failed fits: reference (HodoParam_0, or `--ref`) scaled by the median MIP ratio; `nov2026-04541_05000` also
  replaces U/D fits deviating by > 25% (`--maxdev 0.25`: 3D, 4U)
- dE = (ADC - p0) / (p1 - p0)

## Time: `htof-time.py` (after `htof-param.py`, which writes placeholder TDC rows)

- all HTOF hits, time relative to the BH2 time0 of the event; mean time MT = (t_U + t_D) / 2
- walk: MT - time0 = T + (w_U(dE_U) + w_D(dE_D)) / 2, w(x) = a / sqrt(x) - a (zero at 1 MIP), fitted to the fast
  peak in dE slices (0.3-4 MIP); S: t_S - time0 vs dE_S. PHC Type 1: p0 = a, p1 = 0, p2 = a
- delta: walk-corrected t_U - t_D at the slab centre (ln(dE_U / dE_D) = 0)
- offsets: U = T - Tref + delta / 2, D = T - Tref - delta / 2, S = T_S - Tref; Tref = 0.139 ns (HodoParam_0
  convention, Nov 2025) for all beam times
- resolution (MT - time0, Gaussian core): median 0.49 / 0.53 / 0.52 ns (Nov 2025 / Apr 2026 / Nov 2026); S ~1 ns

```
D=/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/htof-calib
python3 htof-param.py fill nov2025 $D 2450                       # histograms of one run (batch job per run)
python3 htof-time.py fill nov2025 $D 2450                        # hit tree of one run
python3 htof-pion-sel.py nov2025 "Nov 2025" $D <runs>
python3 htof-param.py nov2025 "Nov 2025" $D <runs> --nofill
python3 htof-param.py apr2026 "Apr 2026" $D <runs> --ref nov2025 --nofill
python3 htof-param.py nov2026-04292_04540 "Nov 2026, runs 4292-4540" $D <runs> --ref nov2025 --nofill
python3 htof-param.py nov2026-04541_05000 "Nov 2026, runs 4541-5000" $D <runs> --ref nov2026-04292_04540 --maxdev 0.25 --nofill
python3 htof-time.py <tag> "<label>" $D <runs> --tref 0.139      # each tag
```

## Output (`result/`)

- `HodoParam_htof_<tag>`, `HodoPHCParam_htof_<tag>`: HTOF rows in analyzer format
- `htof_param_<tag>.pdf/.tsv`: pedestal and MIP vs HodoParam_0, MIP per run (`_runs.tsv`), pion selection, fits
  per segment
- `htof_time_<tag>.pdf/.tsv`: T, sigma, delta, walk and offsets per channel, fits per segment
