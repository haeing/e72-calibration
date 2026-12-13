# KVC position

## From the pictures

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
`kvc_pos` of `tables/runs.tsv`.

| runs | KVC [mm] |
|---|---|
| 2213-2276 | 250.0 |
| 2279-2487 | 216.5 |
| 2609-2706 | 219.6 |
| 2708-2772 | 205.1 |
| 2774-2797 | 219.7 |
| 3772-3781 | 206.4 |
| 4323-4328 | 209.0 |
| 4360-4362 | 208.6 |
| 4387-4400 | 220.0 |
| 4406-4410 | 202.7 |
| 4413-4429 | 208.4 |
| 4456-4462 | 207.9 |
| 4578-4587 | 208.5 |

Tick fit rms 0.5-1 px (< 0.1 mm); crosshair line and circle midpoint agree within 0.2 mm.

## From the beam

The KVC x is measured with the beam in one run of each KVC position. Code and the full study:
`tpc-calib/kvc-check` (`kvc_rk.cc`, `kvc_check.cc`); result here: `result/kvc_beam.pdf`, `result/kvc_beam.txt`.

- data: K18 track (kbeamK = 1; beam runs TRIG-A-PS, physics runs the prescaled beam trigger TRIG-D-PS without the
  KVC veto) propagated by RK (`RK::PropagateOnce`, HS field map) from the VO plane to the KVC plane; events with one
  in-time KVC segment (|cmt - 2| < 15 ns)
- boundary s|s+1: erf fit of the asymmetry (n_s - n_s+1)/(n_s + n_s+1) vs the RK x; a straight line through the
  boundaries 1|2 .. 5|6 gives the center C (boundary 3|4); segments 0 and 7 are not used (noise hits)
- RK has no energy loss: G4HypTPC with the K-beam tracks of the same run as beam and the KVC at x = 216.78 mm gives
  the bias C_RK,sim - 216.78 (-1.6 .. -2.7 mm); KVC x = 216.78 + C_data - C_RK,sim
- 2153 (KBeam run of the 250 mm range): no D5 reading, K18 with the 735 MeV/c D5 field (-1.187025 T, as 2213, 2264, 2266, 2267 in the param-e72 D5 table)

| runs | beam run | KVC x beam [mm] | picture [mm] | beam - picture |
|---|---|---|---|---|
| 1916-2278 | 2153 | 242.5 | 250.0 | -7.5 |
| 2279-2608 | 2448 | 209.3 | 216.5 | -7.2 |
| 2609-2707 | 2609 | 212.6 | 219.6 | -7.0 |
| 2708-2773 | 2708 | 198.1 | 205.1 | -7.0 |
| 2774-3771 | 2781 | 212.5 | 219.7 | -7.2 |
| 3772-4322 | 3773 | 204.1 | 206.4 | -2.3 |
| 4323-4359 | 4325 | 207.0 | 209.0 | -2.0 |
| 4360-4386 | 4360 | 206.0 | 208.6 | -2.6 |
| 4387-4405 | 4388 | 217.5 | 220.0 | -2.5 |
| 4406-4412 | 4406 | 201.0 | 202.7 | -1.7 |
| 4413-4455 | 4413 | 206.5 | 208.4 | -1.9 |
| 4456-4577 | 4456 | 205.7 | 207.9 | -2.2 |
| 4578-5000 | 4586 | 206.7 | 208.5 | -1.8 |

Check: KBeam run 2294 (range 2279-2608, after the KVC move in 2277) gives 209.6 mm, 2448 209.3 mm.
Range 1916-2278: 2153 (Nov 13, the same tape reading of 250 mm as the pictures of 2213-2276); the physics runs
2263-2278 have no recorded TRIG-D-PS event (only KVC-vetoed triggers).

Statistical errors 0.07-0.16 mm. Beam - picture is constant within a beam time (2025 Nov -7.2 +- 0.2 mm, 2026
-2.1 +- 0.3 mm): the pictures give the relative positions, the tape reference differs between the beam times.

In param-e72 the KVC X of DCGEO (`files/DCGEO/DCGeomParam_e72_run<first>_<last>`, run ranges in `params.yml`) is the
beam value; `kvc_pos` of `tables/runs.tsv` is the picture value.
