# K⁻ beam normalization

True-K fraction f_K and BLC beam-track efficiency ε_BLC of the K-beam trigger, for

    N_K = (K-Beam scaler) · (DAQ-Eff) · f_K        N_K^trk = N_K · ε_BLC

Definitions, values and systematics: [wiki K-Beam-Normalization](https://github.com/haeing/e72-calibration/wiki/K-Beam-Normalization).

- `kbeam-norm-factors.cc`: f_K, ε_BLC, f_K·ε_BLC and the K purity of the tracked sample
  from one K18Tracking ROOT file (K window 3, 4, 6 σ around the K btof peak fitted in that run)
- `result/run<run>.txt`: output for run 2448 (K-beam trigger = TRIG-A-PS, TriggerFlag seg 16)
  and run 2454 (TRIG-D-PS, seg 19)

Input: `bin/K18Tracking` of the analyzer with `usr/UserK18Tracking.cc` (branches `trig_pat`, `btofAll`,
`btofBh2MeanTime`, `ntK18`, `bh2Match`, `nhBh2Good`), files in
`/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/beamcount_rawtdc/`.

```
root -l -b -q -e ".L kbeam-norm-factors.cc+" -e "kbeam_norm_factors(\"run02448_K18Tracking.root\",16)"
```
