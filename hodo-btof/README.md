# BHT time offsets per run and BH2 walk

btof = BHT CMeanTime − BH2 CTime0.

- **BH2 is the reference.** Its time offsets are not changed; its walk (HDPHC) is refit.
- **BHT time offsets** (HDPRM, BHT TDC p0) are set run by run, so that
  - the kaon btof peak is the same in every BHT segment, and
  - the TRIG-C pion btof peak is at 0.

Time resolution of BHT / BH2 / HTOF (HS off, three counters):
[wiki: Hodoscope-Time-Resolution](https://github.com/haeing/e72-calibration/wiki/Hodoscope-Time-Resolution)
(`htof-three.cc`, `UserBtofHtof.cc`, `result/resolution/hsoff/`).

## Parameters

| what | file (analyzer `param/`) | from |
|---|---|---|
| BH2 walk, all runs | `HDPHC/HodoPHCParam_bh2walk` (also `result/walk/`) | `bh2-walk.cc` |
| BHT offsets per run | `HDPRM/HodoParam_btof3_run0NNNN` | `make-run-params.py` |
| conf per run | `conf/analyzer_e72_btof3_run0NNNN.conf` (r2 conf with these HDPRM and HDPHC) | `make-run-params.py` |

shift(run, BHT seg) = S(period, seg) + c(run). The periods are the run lists of
`tpc-calib/physics-runs/runs.tsv`. The table of c(run) is `result/run_offsets_btof3.tsv`.

## Why

- **Run-by-run drift:** the kaon btof moves by 0.3–0.5 ns within a run list (saw-tooth;
  BHT moves more than BH2 relative to the trigger). Kaon − pion stays fixed within a beam
  momentum: 715: −5.45, 735: −5.25 / −5.16, 755: −4.92 ns.
- **Pion reference:** the pions of the BAC-vetoed triggers are biased in time (up to −1 ns)
  and their BH2 ADC is not theirs. TRIG-C (no BAC veto) on-time pions are used.
- **BH2 walk:** the old walk left a 0.23 ns slope of the kaon btof against BH2 dE.
  - Refit on the mean time (t_U + t_D)/2, with U and D sharing p0, p1. A fit of each side
    alone takes the hit position along the slab into the walk.
  - Trigger particles only; kaons and TRIG-C pions together.
  - The curves agree between periods within 0.05 ns, so one fit is used.
- **BHT walk:** not refit. The BHT dE (TOT) is the same for pions and kaons.

## Steps

1. `bh2-walk.cc`: BH2 walk from the BtofCheck trees of all periods.
2. `UserBtofCheck.cc` (analyzer `usr/`, `bin/BtofCheck`): tree `btof` with the BHT and BH2
   times, dE and trigger flags. Run with the new BH2 walk.
3. `bht-offset.cc` (per period, odd runs): S(period, seg). Each BHT segment's kaon peak is
   moved to the median, then one shift puts the TRIG-C pion at 0
   (`result/period/offset_<list>.txt`, `.pdf`).
4. `btof-runcheck.cc` (per run): kaon and TRIG-C pion peaks after S.
5. `make-run-params.py`: c(run) = D(period) − K(run); writes the parameters above and
   `runmanager/runlist/btofcheck-btof3.yml`.
6. `btof-runsummary.cc`: run-by-run PDF (`result/btof_runs_btof3.pdf`).

```
INC='gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")'
root -l -b -q -e "$INC" -e '.L bh2-walk.cc+' \
  -e 'bh2_walk("all.fit", "bh2walk_all", "param/HDPHC/HodoPHCParam_02293", "", "run_offsets.tsv")'
root -l -b -q -e "$INC" -e '.L bht-offset.cc+' \
  -e 'bht_offset("E72Physics_735_2.fit", "offset_735_2", "param/HDPRM/HodoParam_tpchit_test")'
root -l -b -q -e "$INC" -e '.L btof-runcheck.cc+' \
  -e 'btof_runcheck("run02290_BtofCheck.root", "offset_735_2.txt", "chk/run02290.chk")'
python3 make-run-params.py btof3 <offsetDir> chk <out> param/HDPRM/HodoParam_tpchit_test HodoPHCParam_bh2walk
root -l -b -q -e '.L btof-runsummary.cc+' -e 'btof_runsummary("chk", "fit_runs.txt", "btof_runs")'
```

## Status

Checked by rerunning the analyzer with the per-run confs (171 runs,
`result/btof_runs_btof3.pdf`):

- TRIG-C pion: mean +0.001 ns, rms 0.053 ns.
- Kaon peak RMS over the BHT segments: 0.080 → 0.015 ns.
- Kaon btof against BH2 dE: flat within 0.09 ns.

Open:

- 96 runs (raw data on HSM tape, not processed yet) take c(run) from the nearest run
  (`how` column of the run table).
- 735_8 (3772–3781) has no kaon peak and has no parameters.
