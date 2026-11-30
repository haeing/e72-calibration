#!/usr/bin/env python3
'''Gain iteration (type 0 only) for all initializations from one combined MIP MPV measurement.
usage: gain-update-iter.py <in step> <out step> <all-runs gain-group txt> [init=gain-group txt ...]
  p1_new(init, pad) = p1_old(init, pad) * 200 / (MPV_all(pad) * s_init)
  MPV_all(pad): combined fit of all runs if entries >= 200 and MPV error < 8, else the mean of its layer (good pads)
  s_init = mean MPV(init) / mean MPV_all on common good pads (from the per-init txt), 1 if none given.
Reads/writes ~/work/e72/ana/e72/param/TPCPRM/calib/TPCParam_e72_calib_<range>_<step>.'''
import sys, os, glob
P = os.path.expanduser('~/work/e72/ana/e72/param/TPCPRM/calib')
step_in, step_out, alltxt = sys.argv[1:4]
per = dict(a.split('=') for a in sys.argv[4:])
def load(f, good=True):
    d = {}
    for l in open(f):
        if l.startswith('#'): continue
        w = l.split(); n, m, e = float(w[3]), float(w[4]), float(w[5])
        if not good or (n >= 200 and e < 8): d[(int(w[1]), int(w[2]))] = m
    return d
A = load(alltxt)
lay = {}
for (l, r), v in A.items(): lay.setdefault(l, []).append(v)
lmean = {l: sum(v)/len(v) for l, v in lay.items()}
gmean = sum(A.values())/len(A)
print('all runs: good pads %d, mean MPV %.1f' % (len(A), gmean))
for f in sorted(glob.glob('%s/TPCParam_e72_calib_*_%s' % (P, step_in))):
    rng = f.split('calib_')[1].rsplit('_', 1)[0]
    if rng == '2580_2634': continue  # old merged I7 range (split into 2580_2596 and 2599_2634 since 11-12)
    s = 1.
    if rng in per:
        I = load(per[rng]); com = [k for k in I if k in A]
        if len(com) > 100: s = sum(I[k] for k in com)/sum(A[k] for k in com)
    out = f[:-len(step_in)] + step_out
    nfit = nl = 0; lines = []
    for l in open(f):
        w = l.split()
        if len(w) >= 5 and not w[0].startswith('#') and w[2] == '0':
            k = (int(w[0]), int(w[1]))
            if k in A: v = A[k]; nfit += 1
            else: v = lmean.get(k[0], gmean); nl += 1
            w[4] = '%.8f' % (float(w[4]) * 200. / (v * s))
            l = '\t'.join(w) + '\n'
        lines.append(l)
    open(out, 'w').writelines(lines)
    print('%s -> %s: init scale %.4f, pads from fit %d, layer mean %d' % (os.path.basename(f), os.path.basename(out), s, nfit, nl))
