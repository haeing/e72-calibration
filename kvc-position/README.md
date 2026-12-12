# KVC position from the pictures

The pictures (`pictures/kvc_run<first>_<last>_zoom.jpg`) show the KVC card (crosshair) over the tape measure.
`kvc-position.C` reads the tape at the crosshair; the position is relative to runs 2213-2276 = 250 mm.

- tape: the 2 mm ticks, the cm ticks (longest), a linear fit x [px] vs value [cm] from one cm tick read by eye
- card: the vertical crosshair line (green above the bluish card) near the position read by eye;
  check: the midpoint of the inner circle
- inputs: `kvc-pictures.txt` (reference cm tick and approximate crosshair position per picture)

```
root -l -b -q -e '.L kvc-position.C+' -e 'kvc_position()'
```

Output: `result/kvc_position.pdf` (positions, then each picture with the found ticks and lines),
`result/kvc_position.txt`. The values are in param-e72 `scripts/build-runs.py` (`KVC_PIC`), column
`kvc_pos` of `tables/runs.tsv`; 2026 Apr has no picture (212 mm, logbook).

| runs | KVC [mm] |
|---|---|
| 2213-2276 | 250.0 |
| 2279-2487 | 216.5 |
| 2609-2706 | 219.6 |
| 2708-2772 | 205.1 |
| 2774-2797 | 219.7 |
| 4323-4328 | 209.0 |
| 4360-4362 | 208.6 |
| 4387-4400 | 220.0 |
| 4406-4410 | 202.7 |
| 4413-4429 | 208.4 |
| 4456-4462 | 207.9 |
| 4578-4587 | 208.5 |

Tick fit rms 0.5-1 px (< 0.1 mm); crosshair line and circle midpoint agree within 0.2 mm.

In param-e72 the position is the KVC X of DCGEO (`files/DCGEO/DCGeomParam_e72_run<first>_<last>`, run ranges in `params.yml`).
