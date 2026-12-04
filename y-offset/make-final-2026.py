#!/usr/bin/env python3
'''Final 2026 Nov TPCPRM per initialization (run-log boundaries: TPC DAQ restarts at 4375-4377, 4404, 4538-4540).
type0 (gain) and type3 (CoBo) from the base (s2, or the preliminary s2k of 4541-4626); type2 (Y):
  P(pad) = -p0 p1 = <P_base>_layer - dy_RK(layer) + C(pad)
  <P_base>_layer: mean of the base -p0 p1 over the pads of the layer; dy_RK: TPC - K18 RK peak of the layer (rk-layer.cc, layers 4-31 with
  >= 10000 hits; layers 0-3 have almost no beam hits and keep the base layer mean); C: 2026 Nov exclusive pad map
  (pad-offset/exclusive-y/result/pad-y-2026Nov.txt), shifted to zero mean in every layer. p0 = -P / p1.
Output TPCPRM/TPCParam_e72_run<AAAAA>_<BBBBB> and conf analyzer_e72_calib_<a>_<b>_r0.conf (base conf, TPCPRM replaced).
usage: make-final-2026.py [init ...]   (default: all inits whose RK file exists)'''
import os, sys, statistics as st
P = '/group/had/sks/Users/haein/work/e72/ana/e72/param'; H = os.path.dirname(os.path.abspath(__file__))
MAP = '/home/had/haein/work/git/tpc-calib/pad-offset/exclusive-y/result/pad-y-2026Nov.txt'
INITS = {'4292_4372': ('calib/TPCParam_e72_calib_4323_4351_s2', 'analyzer_e72_calib_4323_4351_s2.conf', 'rk-N_run4292-4372'),
         '4381_4403': ('calib/TPCParam_e72_calib_4387_4403_s2', 'analyzer_e72_calib_4387_4403_s2.conf', 'rk-N3_run4387-4403'),
         '4405_4537': ('calib/TPCParam_e72_calib_4405_4427_s2', 'analyzer_e72_calib_4405_4427_s2.conf', 'rk-N4_run4405-4427'),
         '4541_4626': ('calib/TPCParam_e72_calib_4541_4626_s2k', 'analyzer_e72_calib_4541_4626_s2k.conf', 'rk-N_run4541-4626')}
C = {}
for l in open(MAP):
    if l.startswith('#'): continue
    w = l.split(); C[(int(w[0]), int(w[1]))] = float(w[2])
lay = {}
for (L, R), v in C.items(): lay.setdefault(L, []).append(v)
cm = {L: st.mean(v) for L, v in lay.items()}
C = {k: v - cm[k[0]] for k, v in C.items()}
for G in (sys.argv[1:] or INITS):
    base, bconf, rk = INITS[G]
    rkf = f'{H}/result/{rk}.txt'
    if not os.path.exists(rkf): print(f'{G}: no RK file {rk}, skipped'); continue
    dyrk = {}
    for l in open(rkf):
        w = l.split()
        if w and w[0] == 'layer' and int(w[1]) >= 4 and float(w[5]) >= 10000: dyrk[int(w[1])] = float(w[2])
    lines = open(f'{P}/TPCPRM/{base}').readlines(); Pb = {}
    for l in lines:
        w = l.split()
        if len(w) >= 5 and not w[0].startswith('#') and w[2] == '2': Pb[(int(w[0]), int(w[1]))] = -float(w[3]) * float(w[4])
    lm = {}
    for (L, R), v in Pb.items(): lm.setdefault(L, []).append(v)
    lm = {L: st.mean(v) for L, v in lm.items()}
    a, b = G.split('_'); out = f'{P}/TPCPRM/TPCParam_e72_run{int(a):05d}_{int(b):05d}'
    with open(out, 'w') as fo:
        fo.write(f'#\n#  TPCParam_e72_run{int(a):05d}_{int(b):05d}: 2026 Nov final, initialization {a}-{b} (run log TPC DAQ restarts)\n')
        fo.write(f'#  type0/type3 from {base}; type2 = layer mean of the base - (TPC - K18 RK) per layer ({rk}) + 2026 Nov exclusive pad map\n#\n')
        nd = 0
        for l in lines:
            w = l.split()
            if len(w) >= 5 and not w[0].startswith('#') and w[2] == '2':
                k = (int(w[0]), int(w[1])); p1 = float(w[4])
                Pn = lm[k[0]] - dyrk.get(k[0], 0.) + C.get(k, 0.)
                w[3] = '%.8f' % (-Pn / p1); l = '\t'.join(w) + '\n'; nd += 1
            elif l.startswith('#'): continue
            fo.write(l)
    conf = open(f'{P}/conf/{bconf}').read().splitlines()
    conf = [('TPCPRM:\t\t../TPCPRM/TPCParam_e72_run%05d_%05d' % (int(a), int(b))) if c.startswith('TPCPRM') else c for c in conf]
    open(f'{P}/conf/analyzer_e72_calib_{G}_r0.conf', 'w').write('\n'.join(conf) + '\n')
    print(f'{G}: {os.path.basename(out)} (type2 rows {nd}, RK layers {len(dyrk)}: ' + ' '.join('L%d %+.2f' % (L, dyrk[L]) for L in sorted(dyrk) if abs(dyrk[L]) > 0.3) + f'), conf analyzer_e72_calib_{G}_r0.conf')
