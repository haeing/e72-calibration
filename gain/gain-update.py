#!/usr/bin/env python3
'''TPC ADC gain (type 0) update so that the MIP pion cluster dE MPV of every pad becomes 200 (todo 14).
usage: gain-update.py <base TPCPRM> <out TPCPRM> <gain-group txt> [<fallback gain-group txt>]
 p1_new = p1_old * 200 / MPV(pad).
 Pads without a fit in the first txt: if a fallback txt is given (e.g. all runs), its MPV scaled by
 mean(MPV period)/mean(MPV fallback) over the pads fitted in both is used; else the mean MPV of its layer (or of all pads).
Only type 0 rows are changed.'''
import sys
def mpv(path):
    d = {}
    for l in open(path):
        if l.startswith('#'): continue
        w = l.split(); d[(int(w[1]), int(w[2]))] = float(w[4])
    return d
base, out, gtxt = sys.argv[1:4]
m = mpv(gtxt); fb = mpv(sys.argv[4]) if len(sys.argv) > 4 else {}
common = [k for k in m if k in fb]
scale = (sum(m[k] for k in common) / sum(fb[k] for k in common)) if common else 1.
mean = sum(m.values()) / len(m)
lay = {}
for (l, r), v in m.items(): lay.setdefault(l, []).append(v)
lmean = {l: sum(v) / len(v) for l, v in lay.items() if len(v) >= 10}
n_fit = n_fb = n_mean = 0; lines = []
for l in open(base):
    w = l.split()
    if len(w) >= 5 and not w[0].startswith('#') and w[2] == '0':
        k = (int(w[0]), int(w[1]))
        if k in m: v = m[k]; n_fit += 1
        elif k in fb: v = fb[k] * scale; n_fb += 1
        else: v = lmean.get(k[0], mean); n_mean += 1
        w[4] = '%.8f' % (float(w[4]) * 200. / v)
        l = '\t'.join(w) + '\n'
    lines.append(l)
open(out, 'w').writelines(lines)
print('%s: pads from fit %d, fallback %d (scale %.3f), layer mean %d (mean MPV %.1f)' % (out, n_fit, n_fb, scale, n_mean, mean))
