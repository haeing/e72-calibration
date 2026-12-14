# BLC drift-time t0 and XT (BcIn / BcOut) and K18 tracking quality

BLC1 (BcIn) and BLC2 (BcOut) drift chambers: per-wire TDC offset (DCTDC p0) per run and drift function (XT, DCDRFT) per
beam time, from K-beam events. Parameters are in param-e72:

| what | param-e72 file | from |
|---|---|---|
| DCTDC, one file per run | `files/DCTDC/DCTdcParam_e72_run{run:05d}` | `make_dctdc.py`, `make_dctdc_iter2.py` |
| DCDRFT, per beam time | `files/DCDRFT/DCDriftParam_e72_run{01916_03044,03642_04112,04292_05000}.root` | `xt_fit2.C` |

Before: `DCTdcParam_run03773` and `DCDriftParam_run03773.root` for all runs. Other detectors in both files are unchanged.

Data: `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/blc/` (`perrun/`, `dctdc/`, `xtfit/`, `kpi/`, `check/`,
`result/`; the other files there are old K18Tracking outputs).

## Why

- **BLC1 resolution was poor.** The plane resolution was 0.22–0.26 mm, against DCGEO Res 0.196 mm. The BcIn local χ²
  median was 1.4.
- **Cause: drift-time t0 steps between wire halves.** run03773 has one p0 per 16-wire half and one XT per half, but
  the real offsets were not removed:
  - BLC1 U planes: a step of 6–8 ns between w0-15 and w16-31.
  - BLC1 V planes: a step of 8–10 ns in the opposite direction.
  - These steps are the same in all three beam times, including run 3773 itself
    (2026 Nov BLC1b U2/UP2: 8.5 ns instead of 5 ns).
- **Not the XT shape.** With the t0 fixed, the refitted XT differs from run03773 by < 0.06 mm on average (max 0.2–0.3 mm).

## K-beam timing reference

- The BLC hit time is measured against the trigger, which is set by a counter downstream of the BLCs. A slower particle
  reaches the BLC earlier relative to it: π hits are earlier than K hits by
  r_ch · (btof_K − btof_π), with r = 0.63, 0.62, 0.39, 0.35 for BLC1a, BLC1b, BLC2a, BLC2b
  (`result/kpi-tof.tsv`; constant for 0.72–0.76 GeV/c, so time of flight, not time walk).
- At 0.735 GeV/c this is about 3.4 ns for BLC1 and 2 ns for BLC2.
- **The parameters are made with K-beam events** (btof K peak ± 0.6 ns). π hits are 2–3.5 ns off.
  - π plane resolution: BLC1 0.18–0.20 mm. BLC2 is unchanged or up to 0.02 mm worse than before.
  - An event-by-event correction with btof would need a change in the analyzer source. It is not done.

## Method

All steps use the unbiased signed track distance of a hit from its wire:
s_trk = s_hit − r/(1 − h), where h is the hat-matrix leverage of the 4-parameter local straight-line fit.

1. **Per-wire offset** (`xt_wire.C`): in the steep XT region (15–70 ns), Δt = (d − XT(t)) / (dXT/dt). The per-wire
   median, K-beam only.
2. **Beam-time structure** (`make_dctdc.py structure`): the per-wire offsets relative to the run's chamber mean, combined
   over runs, plus the median of the chamber means. This gives one DCTDC per beam time (iteration 1).
3. **Per-run pass** (`perrun-job.sh`, 20 min of each run, 321 runs): per-wire K offsets with the iteration-1 file.
4. **Iteration 2** (`make_dctdc_iter2.py`):
   - Structure: updated from all runs with ≥ 1000 K.
   - Per-run terms: the 4 chamber offsets (BLC1a, BLC1b, BLC2a, BLC2b) of each run, and, for 2025 Nov BLC2b U1 w0-15, the
     run's own half offset (it drifts from +2 to −4.5 ns over 2213–2797).
   - Runs with < 1000 K (HS-off, Beam, FTOF, empty files) and 2361 (job hung) use the beam-time values.
   - Table of the chamber offsets per run: `result/dctdc-run-globals.tsv`.
   - p0' = p0 − Δt/p1 (time = (tdc − p0)·p1, p1 = −0.8333 ns/count).
   - Figures (`dctdc_plot.C`, `result/dctdc-p0.pdf`): Δt per wire for each beam time, chamber and plane, relative to
     run03773; the chamber offset per run; the per-run 2025 Nov BLC2b U1 w0-15 value.
5. **XT** (`xt_fit2.C`): per chamber, plane and half, the Gaussian peak of d in 2 ns drift-time bins, K-beam,
   with the iteration-2 DCTDC.
   - Data: 2025 Nov 8 runs, 2026 Apr 3 runs, 2026 Nov 5 runs.
   - Below 0.5 mm the old XT is kept, blended into the fit up to 0.8 mm. Near the wire the hit-side signed distance is
     folded, which biases it up by about 0.2 mm.
   - Halves with < 12 fitted bins keep the old XT.
   - Figures: `result/xt-fit-<period>.pdf`.
6. **Check** (`bc_quality.C`, `blc_res.C`): full runs 2213, 2486, 2785 (2025 Nov), 3774 (2026 Apr), 4420, 4587
   (2026 Nov), K-beam, old vs new parameters, same events.
   - The production `bin/K18Tracking` with the param-e72 confs gives the same results as the dump bin.

The dump bin is the production `usr/UserK18Tracking.cc` with per-hit branches (`UserK18Tracking-dump.cc`; drift time,
wire, wire position, hit position, z, residual of each BcIn/BcOut hit, and the BcIn track propagated to VO). Compile the
macros in a copy (`blc/macro/` of the data directory), not in this repo.

## Quality per beam time (K-beam, `result/bc-quality.tsv`, figures `result/bc-quality-<period>.pdf`)

| | 2025 Nov old → new | 2026 Apr old → new | 2026 Nov old → new |
|---|---|---|---|
| BcIn track efficiency | 0.962 → 0.977 | 0.935 → 0.961 | 0.943 → 0.965 |
| BcOut track efficiency | 0.632 → 0.633 | 0.717 → 0.717 | 0.701 → 0.701 |
| BcIn χ²/ndf median | 1.40 → 0.91 | 1.27 → 1.00 | 1.40 → 0.93 |
| BcOut χ²/ndf median | 1.20 → 1.07 | 1.11 → 1.05 | 1.20 → 1.10 |
| K18 χ²/ndf median | 2.35 → 2.18 | 2.21 → 2.10 | 2.34 → 2.20 |
| BcIn residual core σ [mm] | 0.205 → 0.131 | 0.196 → 0.134 | 0.210 → 0.134 |
| BcOut residual core σ [mm] | 0.183 → 0.176 | 0.173 → 0.172 | 0.182 → 0.177 |
| K18 track, BcIn residual [mm] | 0.273 → 0.237 | 0.263 → 0.230 | 0.275 → 0.239 |
| K18 track, BcOut residual [mm] | 0.291 → 0.284 | 0.283 → 0.279 | 0.291 → 0.286 |
| BLC1a / 1b plane σ [mm] | 0.250 / 0.230 → 0.150 / 0.152 | 0.233 / 0.217 → 0.154 / 0.151 | 0.257 / 0.238 → 0.152 / 0.155 |
| BLC2a / 2b plane σ [mm] | 0.201 / 0.217 → 0.200 / 0.208 | 0.196 / 0.207 → 0.196 / 0.205 | 0.203 / 0.224 → 0.201 / 0.212 |
| BcIn → VO − BcOut, dy core [mm] | 4.61 → 4.83 | 4.59 → 4.56 | 4.72 → 4.99 |
| BcIn → VO − BcOut, dv core [mrad] | 2.76 → 2.84 | 2.92 → 2.92 | 2.97 → 3.02 |

Notes:

- **Efficiencies:** per K-beam event (btof K peak ± 0.6 ns, BH2 hit). The K18 track exists whenever both local tracks
  exist.
- **BcOut efficiency** is low (0.63–0.72) and does not change with these parameters.
- **Plane σ** = √(σ_biased · σ_unbiased), the median over planes and runs (`result/plane-res.tsv`).
- **BLC2** stays at about 0.2 mm, which is not a t0 effect: BLC2 had small t0 steps.
- **BcIn → VO mismatch:** the BcIn track propagated with the K18 transfer matrix and the fitted momentum, minus the BcOut
  track, at VO. It does not change: it is dominated by the angle kick between BLC1 and BLC2 (about 2.5 mrad·GeV/c in y),
  not by the BLC1 position resolution.
- **ε_BLC:** the BcIn efficiency goes up by 1.5–2.6 %. The K-beam table (`kbeam/`, param-e72 `tables/kbeam.tsv`) is made
  from the K18Tracking outputs with these parameters (`data/.../blc/k18/`, all runs of param-e72 `tables/runs.tsv` with raw
  data): f_K unchanged, ε_BLC ×1.016–1.042 per run, E72Physics N_K_sel ×1.020–1.036.
- **kbeam flags:** the param-e72 USER files have no `KBEAM_BtofK`, so the K18Tracking runs of the conf have kbeamK = −1.
  The `blc/k18/` confs are the param-e72 confs with USER replaced by the analyzer
  `param/USER/UserParam_e72_kbeam_<momentum>` file of the run, which has it (HS-off runs 2585, 2592, 2594–2596: no such
  file for their momentum, kbeamK = −1).
