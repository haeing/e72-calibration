#!/usr/bin/env python3
# HTOF time calibration per beam time: TDC offsets (HodoParam TDC rows) and time walk (HodoPHCParam Type 1)
# of U, D and S of the 34 segments, from all HTOF hits of physics runs (Hodoscope + DstTPCHelixHTOF of the
# same run, for the BH2 time0 of the event). No track selection: the time of an HTOF hit is taken relative to
# the BH2 time0 (time0 + time0_seg_corr), which removes the trigger timing; the fast-particle peak is used.
#   hits:     first TDC hit inside USER HTOF_TDC (U, D) or 680k-712k ch (S); U and D both required for the
#             mean time; t = TDC * -0.0009765625 ns (p0 = 0), dE in MIP from result/param/HodoParam_htof_<tag>
#             (ADC pedestal and MIP of htof-param.py)
#   walk:     mean time MT - time0 = T + (w_U(dE_U) + w_D(dE_D)) / 2, w(x) = a / sqrt(x - b) - a / sqrt(1 - b)
#             (zero at 1 MIP, b fixed to 0 for stability); w_U and w_D are fitted alternately (4 iterations) to the fast peak of
#             MT - time0 in dE slices (Gaussian core), 0.3-4 MIP; S: t_S - time0 against dE_S
#   U - D:    the hit position along the slab moves t_U - t_D by up to +-6 ns; after the walk correction the
#             peak of t_U - t_D at ln(dE_U / dE_D) = 0 (slab centre) is delta; offsets put delta to 0
#   offsets:  shift_U = T - Tref + delta / 2, shift_D = T - Tref - delta / 2, shift_S = T_S - Tref,
#             p0 = shift / -0.0009765625 ch, so that the walk-corrected mean time of a MIP minus time0 is Tref
#             in every segment; Tref = median over the Nov 2025 segments of the mean time minus time0 with the
#             HodoParam_0 offsets (the time convention of HodoParam_0 is kept, now relative to BH2)
#   PHC:      Type 1, ctime = time - p0 / sqrt(|dE - p1|) + p2 with p0 = a, p1 = b, p2 = a / sqrt(1 - b)
# Output per beam time <tag>: result/param/HodoParam_htof_<tag> (TDC rows replaced), result/param/HodoPHCParam_htof_<tag>
# (HTOF rows), result/time/htof_time_<tag>.tsv, result/time/htof_time_<tag>.pdf (--out <dir>: all in <dir>); hit trees per run in
# <data>/time/<tag>/run0NNNN.root.
#
#   python3 htof-time.py fill <tag> <dir> <run>          (hit tree of one run, e.g. one batch job)
#   python3 htof-time.py <tag> "<label>" <dir> <run> [run ...] [--tref <ns>] [--out <dir>]
#   <tag> = <base>-<range> (e.g. nov2026-04541_05000): a run range of a beam time; hit trees of <base>
import math, os, statistics, subprocess, sys
import numpy as np
import ROOT

HERE = os.path.dirname(os.path.abspath(__file__))
P0 = '/home/had/haein/work/e72/ana/e72/param/HDPRM/HodoParam_0'
TWIN = (701362, 721241)  # USER HTOF_TDC (U, D)
SWIN = (680000, 712000)  # S (sum)
GAIN = -0.0009765625  # ns / ch
NSEG = 34
NCAP = 4000  # hits per segment and run kept in the tree
DMIN, DMAX = 0.3, 4.0  # [MIP] dE range of the walk fit
UDS = ('U', 'D', 'S')


def read_param(path):
    a, t = {}, {}
    for l in open(path):
        x = l.split()
        if len(x) == 7 and x[0] == '5':
            k = (int(x[2]), int(x[4]))
            (a if x[3] == '0' else t)[k] = (float(x[5]), float(x[6]))
    return a, t


def tdir(data, tag):
    return f'{data}/time/{tag}'


def fill(tag, data, run):
    ROOT.gROOT.SetBatch(True)
    fh, fd = f'{data}/run{run:05d}_Hodoscope.root', f'{data}/run{run:05d}_DstTPCHelixHTOF.root'
    if not (os.path.exists(fh) and os.path.exists(fd)):
        print(run, 'missing input'); return
    g = ROOT.TFile.Open(fh); h = g.Get('hodo'); f = ROOT.TFile.Open(fd); t = f.Get('htof')
    h.SetBranchStatus('*', 0); t.SetBranchStatus('*', 0)
    for b in ('event_number', 'htof_raw_seg', 'htof_adc_u', 'htof_adc_d', 'htof_adc_s', 'htof_tdc_u', 'htof_tdc_d', 'htof_tdc_s'):
        h.SetBranchStatus(b, 1)
    for b in ('event_number', 'time0', 'time0_seg_corr'):
        t.SetBranchStatus(b, 1)
    os.makedirs(tdir(data, tag), exist_ok=True)
    out = f'{tdir(data, tag)}/run{run:05d}.root'
    o = ROOT.TFile(out + '.tmp', 'recreate')
    tr = ROOT.TTree('th', 'HTOF hits')
    from array import array
    v = {k: array('f', [0.]) for k in ('tu', 'td', 'ts', 'au', 'ad', 'as', 't0')}
    seg = array('i', [0])
    tr.Branch('seg', seg, 'seg/I')
    for k, a in v.items():
        tr.Branch(k, a, f'{k}/F')
    nseg = [0] * NSEG; n = min(h.GetEntries(), t.GetEntries()); bad = 0
    first = lambda vec, w: next((x for x in vec if w[0] < x < w[1]), None)
    for i in range(n):
        h.GetEntry(i); t.GetEntry(i)
        if h.event_number != t.event_number:
            bad += 1; continue
        t0 = t.time0 + t.time0_seg_corr
        if not math.isfinite(t0):
            continue
        for k, s in enumerate(h.htof_raw_seg):
            s = int(s)
            if s >= NSEG or nseg[s] >= NCAP:
                continue
            tu, td, ts = first(h.htof_tdc_u[k], TWIN), first(h.htof_tdc_d[k], TWIN), first(h.htof_tdc_s[k], SWIN)
            if tu is None and td is None and ts is None:
                continue
            seg[0] = s; v['t0'][0] = t0
            for key, x in (('tu', tu), ('td', td), ('ts', ts)):
                v[key][0] = x * GAIN if x is not None else float('nan')
            v['au'][0], v['ad'][0], v['as'][0] = h.htof_adc_u[k], h.htof_adc_d[k], h.htof_adc_s[k]
            tr.Fill(); nseg[s] += 1
        if min(nseg) >= NCAP:
            break
    o.Write(); o.Close(); os.replace(out + '.tmp', out)
    print(run, 'events', i + 1, 'hits', sum(nseg), 'min/seg', min(nseg), 'event mismatch', bad)


def peak(x, lo=None, hi=None, nb=200):
    # Gaussian core of the highest peak: 4 refits within +-1.5 sigma
    if len(x) < 30:
        return float('nan'), float('nan'), None, None
    lo = np.percentile(x, 1) if lo is None else lo; hi = np.percentile(x, 99) if hi is None else hi
    h = ROOT.TH1D(f'pk{np.random.randint(1 << 30)}', '', nb, lo, hi); h.SetDirectory(0)
    h.FillN(len(x), np.asarray(x, dtype='f8'), ROOT.nullptr)
    m = h.GetBinCenter(h.GetMaximumBin()); w = max(0.5, 3 * h.GetBinWidth(1))
    fn = None
    for _ in range(4):
        fn = ROOT.TF1(f'g{np.random.randint(1 << 30)}', 'gaus', m - 1.5 * w, m + 1.5 * w)
        if h.Fit(fn, 'QR0N') != 0:
            break
        m, w = fn.GetParameter(1), abs(fn.GetParameter(2))
    return m, w, h, fn


def walk_fit(x, y, half):
    # peaks of y in dE slices (equal statistics, DMIN-DMAX) and fit c + k * (a / sqrt(x - b) - a / sqrt(1 - b)),
    # k = 0.5 for the mean time; returns (a, b, c), slice points
    sel = (x > DMIN) & (x < DMAX)
    x, y = x[sel], y[sel]
    if len(x) < 400:
        return (0., 0., float('nan')), []
    edges = np.unique(np.percentile(x, np.linspace(0, 100, 17)))
    pts = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (x >= a) & (x < b)
        if s.sum() < 50:
            continue
        ym = np.median(y[s]); m, w, _, _ = peak(y[s], ym - 6, ym + 6, 120)
        if math.isfinite(m):
            pts.append((float(np.median(x[s])), m, w / math.sqrt(s.sum()) + 0.01))
    if len(pts) < 5:
        return (0., 0., float('nan')), pts
    g = ROOT.TGraphErrors(len(pts))
    for i, (px, py, pe) in enumerate(pts):
        g.SetPoint(i, px, py); g.SetPointError(i, 0, pe)
    k = 0.5 if half else 1.0
    fn = ROOT.TF1('wf', f'[2] + {k} * ([0] / sqrt(x - [1]) - [0] / sqrt(1 - [1]))', DMIN, DMAX)
    fn.SetParameters(1.0, 0.0, pts[len(pts) // 2][1]); fn.FixParameter(1, 0.); fn.SetParLimits(0, -5., 20.)
    g.Fit(fn, 'QRN0')
    return (fn.GetParameter(0), fn.GetParameter(1), fn.GetParameter(2)), pts


def wfun(p, x):
    a, b = p[0], p[1]
    return a / np.sqrt(np.clip(x - b, 1e-3, None)) - a / math.sqrt(1 - b)


def load(data, tag, runs):
    v = ROOT.std.vector('string')()
    for r in runs:
        f = f'{tdir(data, tag)}/run{r:05d}.root'
        if os.path.exists(f):
            v.push_back(f)
    d = ROOT.RDataFrame('th', v).AsNumpy(['seg', 'tu', 'td', 'ts', 'au', 'ad', 'as', 't0'])
    return {k: np.asarray(x) for k, x in d.items()}, v.size()


def main():
    args = sys.argv[1:]
    if args[0] == 'fill':
        fill(args[1], args[2], int(args[3])); return
    tref, outd, pard = None, f'{HERE}/result/time', f'{HERE}/result/param'
    if '--tref' in args:
        i = args.index('--tref'); tref = float(args[i + 1]); del args[i:i + 2]
    if '--out' in args:
        i = args.index('--out'); outd = pard = args[i + 1]; del args[i:i + 2]
    tag, label, data, runs = args[0], args[1], args[2], [int(r) for r in args[3:]]
    ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetPaperSize(20, 20)
    for a in 'XYZ':
        ROOT.gStyle.SetLabelFont(132, a); ROOT.gStyle.SetTitleFont(132, a)
    ROOT.gStyle.SetTitleFont(132, ''); ROOT.gStyle.SetLegendFont(132); ROOT.gStyle.SetPalette(ROOT.kBird)
    par = f'{HERE}/result/param/HodoParam_htof_{tag}'
    ra, rt = read_param(par); a0, t0p = read_param(P0)
    D, nrun = load(data, tag.split('-')[0], runs)
    print(f'{tag}: {nrun} runs, {len(D["seg"])} hits')
    res, figs = {}, {}
    for s in range(NSEG):
        m = D['seg'] == s
        tu, td, ts, au, ad, as_, t0 = (D[k][m] for k in ('tu', 'td', 'ts', 'au', 'ad', 'as', 't0'))
        de = lambda adc, u: (adc - ra[s, u][0]) / (ra[s, u][1] - ra[s, u][0])
        du, dd, ds = de(au, 0), de(ad, 1), de(as_, 2)
        b = np.isfinite(tu) & np.isfinite(td) & (du > 0.05) & (dd > 0.05)
        r = 0.5 * (tu + td)[b] - t0[b]; xu, xd = du[b], dd[b]
        c0 = np.median(r); w = np.abs(r - c0) < 15; r, xu, xd = r[w], xu[w], xd[w]
        pu, pd = (0., 0., c0), (0., 0., c0)
        for _ in range(4):
            pu, ptu = walk_fit(xu, r - 0.5 * wfun(pd, xd), True)
            pd, ptd = walk_fit(xd, r - 0.5 * wfun(pu, xu), True)
        rc = r - 0.5 * (wfun(pu, xu) + wfun(pd, xd))
        T, sT, hT, fT = peak(rc, np.median(rc) - 8, np.median(rc) + 8, 160)
        # old convention: mean time - time0 with the HodoParam_0 offsets (no walk)
        Told = T - 0.5 * GAIN * (t0p[s, 0][0] + t0p[s, 1][0])
        # U - D at the slab centre
        q = ((tu - td)[b])[w] - (wfun(pu, xu) - wfun(pd, xd)); lr = np.log(np.clip(xu, 1e-3, None) / np.clip(xd, 1e-3, None))
        c = (np.abs(lr) < 0.15) & (xu > 0.5) & (xd > 0.5)
        delta, sdel, _, _ = peak(q[c], np.median(q[c]) - 8, np.median(q[c]) + 8, 160)
        lin = np.polyfit(lr[np.abs(lr) < 1], q[np.abs(lr) < 1], 1) if (np.abs(lr) < 1).sum() > 50 else (float('nan'),) * 2
        # S
        bs = np.isfinite(ts) & (ds > 0.05)
        rs = ts[bs] - t0[bs]; xs = ds[bs]
        ws = np.abs(rs - np.median(rs)) < 15 if len(rs) else bs[bs]; rs, xs = rs[ws], xs[ws]
        ps, pts_s = walk_fit(xs, rs, False)
        rsc = rs - wfun(ps, xs)
        TS, sTS, hS, fS = peak(rsc, np.median(rsc) - 8, np.median(rsc) + 8, 160) if len(rsc) > 30 else (float('nan'),) * 4
        res[s] = dict(T=T, sT=sT, Told=Told, delta=delta, sdel=sdel, slope=lin[0], pu=pu, pd=pd, ps=ps, TS=TS, sTS=sTS,
                      n=int(len(r)), ns=int(len(rs)))
        figs[s] = (r, xu, xd, ptu, ptd, rc, q, lr, rs, xs, pts_s, rsc)
    if tref is None:
        tref = statistics.median(res[s]['Told'] for s in res if math.isfinite(res[s]['Told']))
        print(f'{tag}: Tref = {tref:.3f} ns (median over segments, HodoParam_0 offsets)')
    # parameters
    new_t, phc = {}, {}
    for s, x in res.items():
        ok = math.isfinite(x['T']) and math.isfinite(x['delta'])
        for u, sh, p in ((0, x['T'] - tref + x['delta'] / 2, x['pu']), (1, x['T'] - tref - x['delta'] / 2, x['pd']),
                         (2, x['TS'] - tref, x['ps'])):
            good = math.isfinite(sh) and (ok or u == 2)
            new_t[s, u] = sh / GAIN if good else rt[s, u][0]
            a, bb = (p[0], p[1]) if good and math.isfinite(p[2]) else (0., 0.)
            phc[s, u] = (a, bb, a / math.sqrt(1 - bb) if a else 0.)
    os.makedirs(outd, exist_ok=True); os.makedirs(pard, exist_ok=True)
    lines = open(par).read().splitlines(True)
    with open(f'{pard}/HodoParam_htof_{tag}', 'w') as o:
        for l in lines:
            x = l.split()
            if len(x) == 7 and x[0] == '5' and x[3] == '1':
                s, u = int(x[2]), int(x[4])
                l = '\t'.join(x[:5] + [f'{new_t[s, u]:.1f}', x[6]]) + '\n'
            o.write(l)
    with open(f'{pard}/HodoPHCParam_htof_{tag}', 'w') as o:
        o.write(f'# HTOF time walk ({label}, htof-time.py): ctime = time - p0/sqrt(|dE-p1|) + p2, dE in MIP\n')
        o.write('#CId\tPlId\tSegId\tUorD\tType\tnParam\tp0\tp1\tp2\n')
        for s in range(NSEG):
            for u in range(3):
                a, bb, c = phc[s, u]
                o.write(f'5\t0\t{s}\t{u}\t1\t3\t{a:.6f}\t{bb:.6f}\t{c:.6f}\n')
    with open(f'{outd}/htof_time_{tag}.tsv', 'w') as o:
        o.write(f'# {label}: HTOF time calibration (htof-time.py), Tref = {tref:.3f} ns, runs {" ".join(map(str, runs))}\n')
        o.write('seg\tUDS\tn\tT_ns\tsigma_ns\tdelta_ns\tdUD_dlnr_ns\twalk_a\twalk_b\toffset\toffset_P0\n')
        for s, x in res.items():
            for u, p in ((0, x['pu']), (1, x['pd']), (2, x['ps'])):
                T, sg = (x['TS'], x['sTS']) if u == 2 else (x['T'], x['sT'])
                o.write(f'{s}\t{UDS[u]}\t{x["ns"] if u == 2 else x["n"]}\t{T:.3f}\t{sg:.3f}\t{x["delta"]:.3f}\t{x["slope"]:.3f}\t'
                        f'{phc[s, u][0]:.4f}\t{phc[s, u][1]:.4f}\t{new_t[s, u]:.1f}\t{t0p[s, u][0]:.1f}\n')
    draw(tag, label, outd, res, figs, tref)
    print(f'{tag}: sigma(mean time) median {statistics.median(x["sT"] for x in res.values()):.3f} ns, '
          f'S {statistics.median(x["sTS"] for x in res.values() if math.isfinite(x["sTS"])):.3f} ns')


def draw(tag, label, outd, res, figs, tref):
    c = ROOT.TCanvas('c', '', 900, 900); pages, keep = [], []

    def page():
        e = f'{outd}/htof_time_{tag}_{len(pages)}.eps'; c.Print(e); pages.append(e)
    # summary
    segs = sorted(res)
    for key, yt, nm in (('sT', 'sigma [ns]', 'Mean time resolution (walk corrected, Gaussian core)'),
                        ('delta', 't_{U} - t_{D} at the slab centre [ns]', 'U - D at the slab centre before the new offsets'),
                        ('T', 'MT - time0 [ns]', 'Walk-corrected mean time - time0 of a MIP (p0 = 0)')):
        c.Clear(); c.SetGrid()
        g = ROOT.TGraph(); [g.AddPoint(s, res[s][key]) for s in segs if math.isfinite(res[s][key])]
        g.SetTitle(f'{nm} ({label});HTOF segment;{yt}'); g.SetMarkerStyle(20); g.SetMarkerColor(ROOT.kBlue + 1); g.Draw('AP')
        lg = ROOT.TLegend(0.6, 0.82, 0.88, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
        if key == 'sT':
            g2 = ROOT.TGraph(); [g2.AddPoint(s, res[s]['sTS']) for s in segs if math.isfinite(res[s]['sTS'])]
            g2.SetMarkerStyle(24); g2.SetMarkerColor(ROOT.kRed + 1); g2.Draw('P')
            lg.AddEntry(g, '(U + D) / 2', 'p'); lg.AddEntry(g2, 'S (sum)', 'p'); lg.Draw(); keep += [g2]
            g.SetMinimum(0)
        keep += [g, lg]; page()
    c.Clear(); c.SetGrid()
    gs = [ROOT.TGraph() for _ in range(3)]
    for s in segs:
        for u, p in enumerate((res[s]['pu'], res[s]['pd'], res[s]['ps'])):
            gs[u].AddPoint(s, wfun(p, np.array([0.5]))[0])
    gs[0].SetTitle(f'Walk at 0.5 MIP relative to 1 MIP ({label});HTOF segment;w(0.5 MIP) [ns]')
    lg = ROOT.TLegend(0.6, 0.80, 0.88, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
    for u, (g, col, ms) in enumerate(zip(gs, (ROOT.kBlue + 1, ROOT.kRed + 1, ROOT.kGreen + 2), (20, 21, 24))):
        g.SetMarkerStyle(ms); g.SetMarkerColor(col); g.Draw('AP' if u == 0 else 'P'); lg.AddEntry(g, UDS[u], 'p')
    lg.Draw(); keep += gs + [lg]; page(); c.SetGrid(0, 0)
    # per segment: 3 x 3 pads
    for s in segs:
        r, xu, xd, ptu, ptd, rc, q, lr, rs, xs, pts_s, rsc = figs[s]; x = res[s]
        c.Clear(); c.Divide(3, 3, 0.002, 0.002)
        c0 = np.median(r) if len(r) else 0.

        def h2(i, name, xv, yv, xr, yr, title, curve=None, pts=None):
            p = c.cd(i); p.SetLogz(); p.SetLeftMargin(0.16); p.SetRightMargin(0.04)
            h = ROOT.TH2D(f'{name}{s}', title, 60, *xr, 80, *yr); h.SetDirectory(0)
            if len(xv):
                h.FillN(len(xv), np.asarray(xv, 'f8'), np.asarray(yv, 'f8'), ROOT.nullptr)
            h.Draw('col'); keep.append(h)
            if pts:
                g = ROOT.TGraph(); [g.AddPoint(a, b) for a, b, _ in pts]; g.SetMarkerStyle(20); g.SetMarkerSize(0.6)
                g.SetMarkerColor(ROOT.kBlack); g.Draw('P'); keep.append(g)
            if curve:
                f = ROOT.TF1(f'c{name}{s}', curve, max(xr[0], DMIN), xr[1]); f.SetLineColor(ROOT.kRed); f.SetLineWidth(2)
                f.Draw('same'); keep.append(f)

        def h1(i, name, v, title, pk):
            p = c.cd(i); p.SetLeftMargin(0.16); p.SetRightMargin(0.04)
            m = pk[0] if math.isfinite(pk[0]) else 0.
            h = ROOT.TH1D(f'{name}{s}', title, 120, m - 6, m + 6); h.SetDirectory(0)
            if len(v):
                h.FillN(len(v), np.asarray(v, 'f8'), ROOT.nullptr)
            h.SetLineColor(ROOT.kBlack); h.Draw('hist'); keep.append(h)
            if math.isfinite(pk[0]):
                f = ROOT.TF1(f'f{name}{s}', 'gaus', pk[0] - 1.5 * pk[1], pk[0] + 1.5 * pk[1])
                h.Fit(f, 'QRN0'); f.SetLineColor(ROOT.kRed); f.SetLineWidth(2); f.Draw('same'); keep.append(f)
        pu, pd, ps = x['pu'], x['pd'], x['ps']
        h2(1, 'wu', xu, r - 0.5 * wfun(pd, xd), (0, 4), (c0 - 6, c0 + 6),
           f'seg {s}: MT - time0 vs dE_{{U}} (D walk removed);dE_{{U}} [MIP];[ns]',
           f'{pu[2]} + 0.5 * ({pu[0]} / sqrt(x - {pu[1]}) - {pu[0]} / sqrt(1 - {pu[1]}))', ptu)
        h2(2, 'wd', xd, r - 0.5 * wfun(pu, xu), (0, 4), (c0 - 6, c0 + 6),
           f'seg {s}: MT - time0 vs dE_{{D}} (U walk removed);dE_{{D}} [MIP];[ns]',
           f'{pd[2]} + 0.5 * ({pd[0]} / sqrt(x - {pd[1]}) - {pd[0]} / sqrt(1 - {pd[1]}))', ptd)
        h1(3, 'mt', rc, f'seg {s}: MT - time0, walk corrected, #sigma = {x["sT"]:.2f} ns;[ns];hits', (x['T'], x['sT']))
        h2(4, 'ud', lr, q, (-2, 2), (-10, 10), f'seg {s}: t_{{U}} - t_{{D}} (walk corr.) vs ln(dE_{{U}}/dE_{{D}});ln(dE_{{U}}/dE_{{D}});[ns]')
        h1(5, 'dl', q[(np.abs(lr) < 0.15)], f'seg {s}: t_{{U}} - t_{{D}} at the centre, #delta = {x["delta"]:.2f} ns;[ns];hits',
           (x['delta'], x['sdel']))
        cs = np.median(rs) if len(rs) else 0.
        h2(7, 'ws', xs, rs, (0, 4), (cs - 6, cs + 6), f'seg {s}: t_{{S}} - time0 vs dE_{{S}};dE_{{S}} [MIP];[ns]',
           f'{ps[2]} + ({ps[0]} / sqrt(x - {ps[1]}) - {ps[0]} / sqrt(1 - {ps[1]}))' if math.isfinite(ps[2]) else None, pts_s)
        h1(8, 'st', rsc, f'seg {s}: t_{{S}} - time0, walk corrected, #sigma = {x["sTS"]:.2f} ns;[ns];hits', (x['TS'], x['sTS']))
        page()
    subprocess.run(['gs', '-q', '-dNOPAUSE', '-dBATCH', '-dEPSCrop', '-dAutoRotatePages=/None', '-sDEVICE=pdfwrite',
                    f'-sOutputFile={outd}/htof_time_{tag}.pdf'] + pages, check=True)
    for e in pages:
        os.remove(e)
    print(f'{outd}/htof_time_{tag}.pdf ({len(pages)} pages)')


if __name__ == '__main__':
    main()
