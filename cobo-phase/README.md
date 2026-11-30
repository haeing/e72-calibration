# CoBo clock-time correction

CoBo clock step (TPCPRM type3 p1) per TPC initialization, from the TPC hit - BcOut residual Y vs CoBo clock.

- `cobo-clock.cc`: step fit of one DstTPCHitBcOutTracking
- `cobo-clock-draw.cc`: draws `result/<init>_run<first>-<last>/cobo-clock-run<run>.pdf`
  (page 1 p1 values, page 2 raw clock + fit, page 3 after the correction)
- `result/runs.txt`: parameter used for page 3 of each run

PDF, ROOT and DST files are in `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/cobo-phase/<dir>/` (linked here).

```
root -l -b -q -e ".L cobo-clock-draw.cc+" -e "cobo_clock_draw()"
```
