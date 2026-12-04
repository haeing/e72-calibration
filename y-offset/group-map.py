#!/usr/bin/env python3
'''Pad-by-pad TPC Y map per period from the exclusive residuals (same per-init input A as common-map.py).
Periods: 2025Nov (I3a I3b I4 I5 I6 I7a I7b I8 I9, AsAd-problem inits included), 2026Apr (I17), 2026Nov (N1-N4).
Map = weighted mean of A over the period's inits (pad Y term relative to the layer mean); pads not measured in the period take the
common map of all inits, then the I5 r0 structure. Output result/pad-y-<period>.txt ("layer row C[mm] ninit source").'''
import statistics as st, os
H = os.path.dirname(os.path.abspath(__file__))
src = open(f'{H}/common-map.py').read().split("C = combine()")[0]
g = {'__file__': f'{H}/common-map.py'}; exec(src, g); A, base, layer_sub, combine = g['A'], g['base'], g['layer_sub'], g['combine']
periods = {'2025Nov': ['I3a', 'I3b', 'I4', 'I5', 'I6', 'I7a', 'I7b', 'I8', 'I9'], '2026Apr': ['I17'], '2026Nov': ['N1', 'N2', 'N3', 'N4']}
Call = combine(); bl = layer_sub({k: (v, 1.) for k, v in base.items()})
for p, mem in periods.items():
    C = {}
    for nm in mem:
        for k, (v, e) in A[nm].items():
            s = C.setdefault(k, [0., 0., 0]); s[0] += v / e**2; s[1] += 1 / e**2; s[2] += 1
    n = {'period': 0, 'common': 0, 'I5-r0': 0}
    with open(f'{H}/result/pad-y-{p}.txt', 'w') as fo:
        fo.write('# layer row C[mm] ninit source  (pad Y term relative to the layer mean; period %s: %s)\n' % (p, ' '.join(mem)))
        for k in sorted(base):
            if k in C: v, c, s = C[k][0] / C[k][1], C[k][2], 'period'
            elif k in Call: v, c, s = Call[k][0], Call[k][1], 'common'
            else: v, c, s = bl[k][0], 0, 'I5-r0'
            n[s] += 1; fo.write('%d %d %.4f %d %s\n' % (k[0], k[1], v, c, s))
    print('%-13s %s: pads from the period %d, common %d, I5 r0 %d' % (p, ' '.join(mem), n['period'], n['common'], n['I5-r0']))

# leave-one-out check within each period: rms over pads of A - (period map without that init)
with open(f'{H}/result/pad-y-period-check.txt', 'w') as fo:
    fo.write('# period init | pads | rms(A - map without the init) [mm]\n')
    for p, mem in periods.items():
        for nm in mem:
            if len(mem) < 2: continue
            C = {}
            for o in mem:
                if o == nm: continue
                for k, (v, e) in A[o].items():
                    s_ = C.setdefault(k, [0., 0.]); s_[0] += v / e**2; s_[1] += 1 / e**2
            d = [v - C[k][0] / C[k][1] for k, (v, e) in A[nm].items() if k in C]
            line = '%s %s | %d | %.3f' % (p, nm, len(d), st.pstdev(d)); fo.write(line + '\n'); print(line)
