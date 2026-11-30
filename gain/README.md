# TPC gain calibration

Pad gain (TPCPRM type0) so that the MIP pion cluster dE MPV of every pad is 200, from DstTPCK18HelixTracking.
Final gain = s5 (= r0): TPCParam_e72_20260626 -> s4 (`gain-update.py`) -> s5 (`gain-update-iter.py`).

- `physics-padgain-k18.cc`: MIP cluster dE per pad of one run
- `padgain-draw.cc`: draws `gain-run<run>_<gain>.pdf` (page 1 values, page 2 MIP selection, MPV map, MPV distribution)
- `gain-group.cc`: combined MPV per pad of a set of runs (`gain-group-<label>.{pdf,root,txt}`)
- `gain-update.py` (s4), `gain-update-iter.py` (s5)

`result/<init>_run<first>-<last>/`: `_s4` = measured with the s4 gain (input of s5, 25 runs, MPV 194), `_s5` = with the final gain (2447 2451 2454 2458, MPV 200.1).
`result/all/gain-group-all25_s4`: all 25 runs combined. `result/runs.txt`: runs and gains.

PDF and ROOT files are in `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/<dir>/` (linked here); the s4 fit inputs (gain 20260626, 26 runs) are in `s4-fit-input_20260626/` there.

```
root -l -b -q -e ".L padgain-draw.cc+" -e 'padgain_draw("", "/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain")'
root -l -b -q -e ".L gain-group.cc+" -e 'gain_group("2447,2451,2454,2458", "I5-4runs_s5", "s5", "result/I5_run2447-2468")'
```
