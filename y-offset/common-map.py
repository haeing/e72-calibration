#!/usr/bin/env python3
'''Common pad-by-pad TPC Y map (2025 + 2026) from the exclusive residuals of every initialization
(result/calibration-exY/pad-y-offset-run<a>_<b>_1_size1.txt, pads with status 0/1 and >= 100 hits).
Per init and pad: A = -(p0 p1) of its current TPCPRM type2 - dy (pad Y term of the corrected parameter: y = (ct - p0) p1, p0 += dy/p1), minus the
mean of A over the measured pads of that layer (layer / CoBo / init offsets are set separately from the K18 RK track).
Common map C(pad) = weighted mean of A over the inits (weight 1/err^2, err floor 0.05 mm). Pads measured in no init keep the
I5 r0 pad structure (its -(p0 p1) minus layer mean). Check: for every init, rms over pads of A - C_without_that_init (leave-one-out).
Output result/common-pad-y.txt ("layer row C[mm] ninit source"), result/common-pad-y-check.txt.'''
import glob, statistics as st, os
H = os.path.dirname(os.path.abspath(__file__)); PO = os.path.dirname(H)
names = {'02275_02280': ('I3a', '2263_2287'), '02382_02386': ('I3b', '2290_2388'), '02408_02421': ('I4', '2408_2441'),
         '02447_02451': ('I5', '2447_2468'), '02486_02487': ('I6', '2485_2546'), '02595_02596': ('I7a', '2580_2596'),
         '02612_02615': ('I7b', '2599_2634'), '02647_02652': ('I8', '2647_2655'), '02682_02710': ('I9', '2680_2806'),
         '03772_03775': ('I17', '3748_3782'), '04349_04351': ('N1', '4323_4351'), '04361_04362': ('N2', '4360_4362'),
         '04393_04399': ('N3', '4387_4403'), '04415_04421': ('N4', '4405_4427')}
def prm(G, S):
    d = {}
    for l in open(f'{PO}/param_history/calibration-exY/TPCPRM_{G}_{S}'):
        w = l.split()
        if len(w) >= 5 and not w[0].startswith('#') and w[2] == '2': d[(int(w[0]), int(w[1]))] = -float(w[3]) * float(w[4])
    return d
def layer_sub(d):
    lay = {}
    for (L, R), (v, e) in d.items(): lay.setdefault(L, []).append(v)
    lm = {L: st.mean(v) for L, v in lay.items()}
    return {k: (v - lm[k[0]], e) for k, (v, e) in d.items()}
A = {}; base = None
for f in sorted(glob.glob(f'{PO}/result/calibration-exY/pad-y-offset-run*_1_size1.txt')):
    k = os.path.basename(f).split('pad-y-offset-run')[1].split('_1_')[0]; nm, G = names[k]; S = 's2' if nm.startswith('N') else 'r0'
    P = prm(G, S)
    if nm == 'I5': base = P
    d = {}
    for l in open(f):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        L, R, n, s, dy, e = int(w[1]), int(w[2]), float(w[3]), int(w[4]), float(w[5]), float(w[6])
        if s in (0, 1) and n >= 100 and (L, R) in P: d[(L, R)] = (P[(L, R)] - dy, max(e, 0.05))  # p0_new = p0 + dy/p1 -> -(p0 p1) decreases by dy
    A[nm] = layer_sub(d)
def combine(skip=None):
    C = {}
    for nm, d in A.items():
        if nm == skip: continue
        for k, (v, e) in d.items():
            s = C.setdefault(k, [0., 0., 0]); s[0] += v / e**2; s[1] += 1 / e**2; s[2] += 1
    return {k: (s[0] / s[1], s[2]) for k, s in C.items()}
C = combine()
bl = layer_sub({k: (v, 1.) for k, v in base.items()})
with open(f'{H}/result/common-pad-y.txt', 'w') as fo:
    fo.write('# layer row C[mm] ninit source  (common pad Y term relative to the layer mean; inits: %s)\n' % ' '.join(A))
    nfill = 0
    for (L, R) in sorted(base):
        if (L, R) in C: fo.write('%d %d %.4f %d exclusive\n' % (L, R, C[(L, R)][0], C[(L, R)][1]))
        else: fo.write('%d %d %.4f 0 I5-r0\n' % (L, R, bl[(L, R)][0])); nfill += 1
print('common map: pads %d, from exclusive residuals %d, filled from I5 r0 %d' % (len(base), len(base) - nfill, nfill))
with open(f'{H}/result/common-pad-y-check.txt', 'w') as fo:
    fo.write('# init | pads | rms(A - C_leave-one-out) all, inner L0-9, outer L10-31 [mm] | rms(A) (= structure) | rms(dy) (current params)\n')
    for nm, d in A.items():
        Cl = combine(nm); diff = [(k, v - Cl[k][0]) for k, (v, e) in d.items() if k in Cl]
        allr = st.pstdev([x for k, x in diff]); inn = st.pstdev([x for k, x in diff if k[0] < 10]); out = st.pstdev([x for k, x in diff if k[0] >= 10])
        line = '%-4s | %5d | %.3f %.3f %.3f | %.2f' % (nm, len(diff), allr, inn, out, st.pstdev([v for v, e in d.values()]))
        fo.write(line + '\n'); print(line)
