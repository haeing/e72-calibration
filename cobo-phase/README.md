# CoBo clock-time correction

CoBo clock step (TPCPRM type3 p1) per TPC initialization, from the TPC hit - BcOut residual Y vs CoBo clock.

- `cobo-clock.cc`: step fit of one DstTPCHitBcOutTracking
- `cobo-clock-draw.cc`: draws `result/<init>_run<first>-<last>/cobo-clock-run<run>.pdf`
  (page 1 p1 values, page 2 raw clock + fit, page 3 after the correction)
- `result/runs.txt`: parameter used for page 3 of each run (final `analyzer_e72_calib_<first>_<last>_r0.conf`)

2026 Nov initializations follow the run log (TPC DAQ restart): N1 4292-4372, N2 4381-4403, N3 4405-4537, N4 4541-4626 (K -0.735 runs).

PDF, ROOT and DST files are in `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/cobo-phase/<dir>/` (linked here).

```
root -l -b -q -e ".L cobo-clock-draw.cc+" -e "cobo_clock_draw()"
```
