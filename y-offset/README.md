# TPC Y offset (pad by pad)

Pad-by-pad TPC Y from exclusive helix residuals (DstTPCHelixCalibration: the hit's layer is left out of the fit, cluster size 1).

- `pad-y-offset.cc`: exclusive residual Y per pad of a set of runs
- `exy-map-draw.cc`: per initialization a pad map and the residual vs pad id
  - `result/exy-map-2025.pdf`: 2025 inits with the final r0 parameters (input txt in `result/exy-2025/`)
  - `result/exy-map-2026.pdf`: 2026 Nov inits with the final parameters, then with the s2 parameters (input in `result/exy-2026/`)
  - `result/exY-final-check.txt`: pad rms per 2026 init, final vs s2
- `common-map.py`, `group-map.py`: pad Y map per period (`result/pad-y-{2025Nov,2026Apr,2026Nov}.txt`, check `result/pad-y-period-check.txt`);
  2025 keeps the r0 pad structure
- `rk-layer.cc`: TPC - K18 RK per layer (`result/rk-N<i>_run<a>-<b>.txt`)
- `make-final-2026.py`: 2026 Nov final TPCPRM (`TPCParam_e72_run<a>_<b>`) = s2 gain and CoBo + layer mean - RK per layer + 2026Nov pad map

PDF and ROOT files are in `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/y-offset/pad/` (linked here).
