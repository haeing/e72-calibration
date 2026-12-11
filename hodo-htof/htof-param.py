#!/usr/bin/env python3
# HTOF HodoParam (ADC pedestal, MIP and TDC offset of U, D and S of the 34 segments) per beam time
# from physics runs: Hodoscope (bin/Hodoscope) + DstTPCHelixHTOF outputs of the same run.
#   pedestal: Gaussian fit of the core (+-1.5 sigma) around the most probable ADC of events without a
#             TDC hit in the channel
#   pion sample (MIP and TDC): TPC-matched tracks, not beam and not accidental, 0.3 < p < 0.8 GeV/c, TPC dE/dx
#             within -2 to +1.5 sigma of the pion band fitted in the data of the beam time
#             (result/dedx_pion_band_<tag>.json from tpc-calib/htof-adc/dedx-pion-band.py; the analyzer
#             PID word 1 expects the band at the wrong dE/dx scale); see htof-pion-sel.py
#   MIP:      ADC of the pion sample at the matched HTOF segment, path-length corrected with the pedestal of the
#             run (pedestal fit of the first NPED events): histogram of P0 + (ADC - ped_run) |cos incidence|
#             (P0 = HodoParam_0 pedestal, the reference of the histogram), maximum of a Landau fit around the peak;
#             MIP = ped + (maximum - P0)
#   TDC:      first raw TDC hit of the pion sample inside USER HTOF_TDC (S: 680k-712k ch), Gaussian peak;
#             offset = peak - C, C = median over the Nov 2025 channels of (peak - HodoParam_0 offset),
#             i.e. the time convention of HodoParam_0 (2025 Nov online) is kept for all beam times
#   HodoParam: dE = (ADC - p0) / (p1 - p0) with p0 = pedestal, p1 = MIP;
#              time = (TDC - p0) * p1 with p0 = offset, p1 = -0.0009765625 ns/ch
# Output per beam time <tag>: result/HodoParam_htof_<tag> (HTOF rows, analyzer format),
# result/htof_param_<tag>.tsv, result/htof_param_<tag>.pdf (summary vs HodoParam_0, stability vs run,
# then one page per segment with the fits) and result/hist/<tag>/run0NNNN.root (histograms per run).
#
#   python3 htof-param.py <tag> "<label>" <dir>[,<dir>...] <run> [run ...]
#   python3 htof-param.py <tag> "<label>" <dir>[,<dir>...] <run> [run ...] --c <C>   (TDC constant given)
#   ... --ref <tag>  (fallback for channels without a valid fit: result of <tag> instead of HodoParam_0)
#   ... --maxdev <f>  (with --ref: U/D MIP fits deviating by more than f from the reference x the period scale are
#                      replaced by the reference x the period scale, for run ranges with few pions)
#   ... --nofill   (fits and PDF from the existing result/hist/<tag>/ histograms)
#   <tag> = <base>-<range> (e.g. nov2026-04541_05000): a run range of a beam time; histograms and pion band of <base>
#   python3 htof-param.py fill <tag> <dir>[,<dir>...] <run>   (histograms of one run, e.g. one batch job)
import bisect, json, math, os, statistics, subprocess, sys
from multiprocessing import Pool
import ROOT

HERE = os.path.dirname(os.path.abspath(__file__))
ANA = '/home/had/haein/work/e72/ana/e72'
P0 = f'{ANA}/param/HDPRM/HodoParam_0'
TWIN = (701362, 721241)  # USER HTOF_TDC (U, D)
SWIN = (680000, 712000)  # S (sum) TDC: peak near 695k, outside HTOF_TDC
GAIN_T = -0.0009765625
PMIN, PMAX = 0.3, 0.8  # [GeV/c] pion momentum (TPC helix) for the MIP and TDC samples
NPED = 30000  # events for the pedestal of the run (path-length correction of the MIP sample)


def load_band(tag):
    # pion dE/dx band (p, mean, sigma per slice) and the n-sigma window of the beam time
    b = json.load(open(f'{HERE}/result/dedx_pion_band_{tag}.json'))
    return b['p'], b['mean'], b['sigma'], b['nsig']


def in_band(band, p, de):
    ps, ms, ws, (lo, hi) = band
    i = min(max(bisect.bisect_left(ps, p), 1), len(ps) - 1)
    f = (p - ps[i - 1]) / (ps[i] - ps[i - 1])
    m = ms[i - 1] + f * (ms[i] - ms[i - 1]); w = ws[i - 1] + f * (ws[i] - ws[i - 1])
    return m + lo * w < de < m + hi * w
NSEG, UD = 34, ('U', 'D', 'S')


def read_param(path):
    a, t = {}, {}
    for l in open(path):
        x = l.split()
        if len(x) == 7 and x[0] == '5':
            k = (int(x[2]), int(x[4]))
            (a if x[3] == '0' else t)[k] = (float(x[5]), float(x[6]))
    return a, t


def ref():
    return read_param(P0)


def find(dirs, run, kind):
    for d in dirs:
        f = f'{d}/run{run:05d}_{kind}.root'
        if os.path.exists(f):
            return f
    return None


def fill(arg):
    run, dirs, out, band = arg
    ROOT.gROOT.SetBatch(True)
    fh, fd = find(dirs, run, 'Hodoscope'), find(dirs, run, 'DstTPCHelixHTOF')
    if not (fh and fd):
        return run, 0
    a0, _ = ref()
    g = ROOT.TFile.Open(fh); h = g.Get('hodo')
    f = ROOT.TFile.Open(fd); t = f.Get('htof')
    o = ROOT.TFile(out, 'recreate')
    H = {}
    for s in range(NSEG):
        for u in range(3):
            H['p', s, u] = ROOT.TH1D(f'p{s}_{u}', '', 1000, 0, 1000)
            H['m', s, u] = ROOT.TH1D(f'm{s}_{u}', '', 1024, 0, 4096)
            H['t', s, u] = ROOT.TH1D(f't{s}_{u}', '', 500, 680000, 730000)
    H['bh2'] = ROOT.TH1D('bh2', '', 500, 700000, 750000)  # BH2 raw TDC (U, first hit, all segments)
    for k in H.values():
        k.SetDirectory(o)
    n = min(h.GetEntries(), t.GetEntries())
    # pedestal of the run (first NPED events): the path-length correction scales ADC - pedestal
    hq = {(s, u): ROOT.TH1D(f'q{s}_{u}', '', 1000, 0, 1000) for s in range(NSEG) for u in range(3)}
    for i in range(min(n, NPED)):
        h.GetEntry(i)
        for k, s in enumerate(h.htof_raw_seg):
            s = int(s)
            if s < NSEG:
                for u, adc, tdc in ((0, h.htof_adc_u[k], h.htof_tdc_u[k]), (1, h.htof_adc_d[k], h.htof_tdc_d[k]),
                                    (2, h.htof_adc_s[k], h.htof_tdc_s[k])):
                    if len(tdc) == 0:
                        hq[s, u].Fill(adc)
    pr = {}
    for k, hh in hq.items():
        hh.SetDirectory(0)
        pr[k] = fit_ped(hh)[0] if hh.GetEntries() > 200 else a0[k][0]
    for i in range(n):
        h.GetEntry(i); t.GetEntry(i)
        for k in range(len(h.bh2_raw_seg)):
            for x in h.bh2_tdc_u[k]:
                H['bh2'].Fill(x); break
        idx = {int(s): k for k, s in enumerate(h.htof_raw_seg)}
        for s, k in idx.items():
            # pedestal: events without any TDC hit in the channel
            if s < NSEG:
                for u, adc, tdc in ((0, h.htof_adc_u[k], h.htof_tdc_u[k]), (1, h.htof_adc_d[k], h.htof_tdc_d[k]),
                                    (2, h.htof_adc_s[k], h.htof_tdc_s[k])):
                    if len(tdc) == 0:
                        H['p', s, u].Fill(adc)
        for j in range(t.ntTpc):
            s = t.match_hit_seg[j]
            if not s >= 0:
                continue
            # scattered / secondary pions near minimum ionization: no beam or accidental (pile-up beam)
            # track, PMIN < p < PMAX, TPC dE/dx in the pion band of the beam time
            if t.is_beam[j] == 1 or t.is_accidental[j] == 1 or not PMIN < t.mom0[j] < PMAX:
                continue
            if not in_band(band, t.mom0[j], t.dEdx[j]):
                continue
            s = int(s); c = t.extrap_cos_incidence[j]
            if not c > 0 or s not in idx:
                continue
            k = idx[s]
            for u, adc, tdc in ((0, h.htof_adc_u[k], h.htof_tdc_u[k]), (1, h.htof_adc_d[k], h.htof_tdc_d[k]),
                                (2, h.htof_adc_s[k], h.htof_tdc_s[k])):
                H['m', s, u].Fill(a0[(s, u)][0] + (adc - pr[s, u]) * abs(c))
                w = SWIN if u == 2 else TWIN
                for x in tdc:
                    if w[0] < x < w[1]:
                        H['t', s, u].Fill(x); break
    o.Write(); o.Close()
    return run, n


def fit_ped(hp):
    hp.GetXaxis().SetRange(1, 600)
    x0 = hp.GetBinCenter(hp.GetMaximumBin()); hp.GetXaxis().SetRange()
    # core only: the pedestal has a tail to high ADC (small signals without TDC hit)
    fn = ROOT.TF1('fp', 'gaus', x0 - 8, x0 + 8); hp.Fit(fn, 'QR0')
    m, s = fn.GetParameter(1), abs(fn.GetParameter(2))
    fn = ROOT.TF1('fp2', 'gaus', m - 1.5 * s, m + 1.5 * s); hp.Fit(fn, 'QR0')
    return fn.GetParameter(1), abs(fn.GetParameter(2)), fn


def fit_mip(hm, ped):
    # fit (and drawing) histogram rebinned by statistics: 8, 16 or 32 ADC ch per bin
    if hm.GetEntries() < 200:
        return float('nan'), None, None
    n = hm.GetEntries(); hf = hm.Clone(hm.GetName() + 'f'); hf.SetDirectory(0)
    hf.Rebin(2 if n >= 20000 else 4 if n >= 3000 else 8)
    h2 = hm.Clone(hm.GetName() + 'r'); h2.Rebin(4)
    for b in range(1, h2.GetNbinsX() + 1):
        if h2.GetBinCenter(b) < ped + 60:
            h2.SetBinContent(b, 0)
    pk = h2.GetBinCenter(h2.GetMaximumBin()); w = pk - ped
    fn = ROOT.TF1('fm', 'landau', ped + 0.6 * w, ped + 1.8 * w); hf.Fit(fn, 'QR0')
    for _ in range(2):  # refit around the fitted maximum
        pk = fn.GetMaximumX(ped + 0.3 * w, ped + 3 * w); w = pk - ped
        fn = ROOT.TF1('fm', 'landau', ped + 0.65 * w, ped + 1.7 * w); hf.Fit(fn, 'QR0')
    return fn.GetMaximumX(ped + 0.3 * w, ped + 3 * w), fn, hf


def fit_tdc(ht, win):
    # Gaussian peak; failed (nan) below 100 entries, peak outside the window or sigma outside 50-3000 ch
    if ht.GetEntries() < 100:
        return float('nan'), float('nan'), None
    x0 = ht.GetBinCenter(ht.GetMaximumBin())
    fn = ROOT.TF1('ft', 'gaus', x0 - 1500, x0 + 1500); ht.Fit(fn, 'QR0')
    m, s = fn.GetParameter(1), abs(fn.GetParameter(2))
    fn = ROOT.TF1('ft2', 'gaus', m - 1.5 * s, m + 1.5 * s); ht.Fit(fn, 'QR0')
    m, s = fn.GetParameter(1), abs(fn.GetParameter(2))
    if not (win[0] < m < win[1] and 50 < s < 3000):
        return float('nan'), float('nan'), None
    return m, s, fn


def main():
    args = sys.argv[1:]
    if args and args[0] == 'fill':  # one run (batch job): fill <tag> <dir>[,<dir>...] <run>
        tag, dirs, r = args[1], args[2].split(','), int(args[3])
        hd = f'{HERE}/result/hist/{tag}'; os.makedirs(hd, exist_ok=True)
        print(fill((r, dirs, f'{hd}/run{r:05d}.root', load_band(tag))))
        return
    C = None
    nofill = '--nofill' in args
    if nofill:
        args.remove('--nofill')
    rtag = None
    if '--ref' in args:
        i = args.index('--ref'); rtag = args[i + 1]; del args[i:i + 2]
    if '--c' in args:
        i = args.index('--c'); C = float(args[i + 1]); del args[i:i + 2]
    maxdev = None
    if '--maxdev' in args:
        i = args.index('--maxdev'); maxdev = float(args[i + 1]); del args[i:i + 2]
    tag, label, dirs, runs = args[0], args[1], args[2].split(','), [int(r) for r in args[3:]]
    base = tag.split('-')[0]
    ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kWarning; ROOT.gStyle.SetOptStat(0)
    hd = f'{HERE}/result/hist/{base}'; os.makedirs(hd, exist_ok=True)
    todo = [(r, dirs, f'{hd}/run{r:05d}.root', load_band(base)) for r in runs]
    if nofill:
        done = [r for r, d, f, b in todo if os.path.exists(f)]
    else:
        with Pool(min(24, len(todo))) as p:
            done = [r for r, n in p.map(fill, todo) if n]
    print(f'{tag}: {len(done)} runs filled: {done}')
    a0, t0 = ref()
    # sum over runs
    tot = {}
    files = {r: ROOT.TFile.Open(f'{hd}/run{r:05d}.root') for r in done}
    for s in range(NSEG):
        for u in range(3):
            for q in 'pmt':
                hs = None
                for r in done:
                    x = files[r].Get(f'{q}{s}_{u}')
                    if hs is None:
                        hs = x.Clone(f'{q}{s}_{u}_sum'); hs.SetDirectory(0)
                    else:
                        hs.Add(x)
                tot[q, s, u] = hs
    res = {}
    for s in range(NSEG):
        for u in range(3):
            ped, sp, fp = fit_ped(tot['p', s, u])
            mip, fm, hmf = fit_mip(tot['m', s, u], a0[(s, u)][0])
            # the MIP histogram is filled with the HodoParam_0 pedestal: shift to the fitted pedestal
            mipc = ped + (mip - a0[(s, u)][0]) if mip == mip else mip
            tp, ts, ft = fit_tdc(tot['t', s, u], SWIN if u == 2 else TWIN)
            res[s, u] = dict(ped=ped, sped=sp, mip=mipc, nm=int(tot['m', s, u].GetEntries()), tpk=tp, tsig=ts, hmf=hmf, mip0=mip,
                             nt=int(tot['t', s, u].GetEntries()), fp=fp, fm=fm, ft=ft)
    if C is None:
        d = [res[k]['tpk'] - t0[k][0] for k in res if res[k]['tpk'] == res[k]['tpk']]
        C = statistics.median(d)
    print(f'{tag}: TDC constant C = {C:.0f} ch')
    # channels without a valid fit: reference values (HodoParam_htof_<ref> of --ref, else HodoParam_0),
    # MIP - pedestal scaled and TDC offset shifted by the median over the fitted channels of this period
    ra, rt = (a0, t0) if rtag is None else read_param(f'{HERE}/result/HodoParam_htof_{rtag}')
    fb_kg = statistics.median([(r['mip'] - r['ped']) / (ra[k][1] - ra[k][0]) for k, r in res.items()
                            if r['mip'] == r['mip'] and k[1] < 2] or [1.])
    fb_dt = statistics.median([r['tpk'] - C - rt[k][0] for k, r in res.items() if r['tpk'] == r['tpk']] or [0.])
    if maxdev is not None:
        for k, r in res.items():
            if k[1] < 2 and r['mip'] == r['mip'] and \
                    abs((r['mip'] - r['ped']) / (fb_kg * (ra[k][1] - ra[k][0])) - 1) > maxdev:
                print(f'{tag}: seg {k[0]} {"UD"[k[1]]}: MIP fit {(r["mip"] - r["ped"]) / (ra[k][1] - ra[k][0]):.2f} x reference, '
                      f'replaced (--maxdev {maxdev})')
                r['mip'] = float('nan')
    print(f'{tag}: fallback {rtag or "HodoParam_0"}: MIP scale {fb_kg:.3f}, TDC shift {fb_dt:.0f} ch; '
          f'MIP fallback {sum(r["mip"] != r["mip"] for k, r in res.items() if k[1] < 2)}, '
          f'TDC fallback {sum(r["tpk"] != r["tpk"] for r in res.values())}')
    # outputs
    with open(f'{HERE}/result/HodoParam_htof_{tag}', 'w') as o:
        o.write(f'# HTOF rows ({label}, htof-param.py, runs {" ".join(map(str, done))}); TDC offset = peak - {C:.0f}\n')
        o.write('#CId\tPlId\tSegId\tAorT\tUorD\tp0\tp1\n')
        for s in range(NSEG):
            for u in range(3):
                r = res[s, u]
                ped = r['ped']; mip = r['mip'] if r['mip'] == r['mip'] else ped + fb_kg * (ra[s, u][1] - ra[s, u][0])
                r['mip_par'] = mip
                o.write(f'5\t0\t{s}\t0\t{u}\t{ped:.2f}\t{mip:.2f}\n')
        for s in range(NSEG):
            for u in range(3):
                r = res[s, u]
                off = r['tpk'] - C if r['tpk'] == r['tpk'] else rt[s, u][0] + fb_dt
                r['off_par'] = off
                o.write(f'5\t0\t{s}\t1\t{u}\t{off:.1f}\t{GAIN_T}\n')
    with open(f'{HERE}/result/htof_param_{tag}.tsv', 'w') as o:
        o.write(f'# {label}: HTOF calibration (htof-param.py), C = {C:.0f} ch, runs {" ".join(map(str, done))}\n')
        o.write('seg\tUDS\tped\tped_sigma\tped_P0\tmip\tmip_P0\tn_pi\ttdc_peak\ttdc_sigma\tn_tdc\toffset\toffset_P0\tmip_param\toffset_param\n')
        for s in range(NSEG):
            for u in range(3):
                r = res[s, u]
                o.write(f"{s}\t{UD[u]}\t{r['ped']:.1f}\t{r['sped']:.1f}\t{a0[(s, u)][0]:.1f}\t{r['mip']:.1f}\t"
                        f"{a0[(s, u)][1]:.1f}\t{r['nm']}\t{r['tpk']:.0f}\t{r['tsig']:.0f}\t{r['nt']}\t"
                        f"{r['tpk'] - C:.0f}\t{t0[(s, u)][0]:.0f}\t{r['mip_par']:.1f}\t{r['off_par']:.0f}\n")
    # per-run stability: per channel MIP and TDC peak of each run relative to the beam-time value
    stab = {}
    bh2ref, bh2pk = None, {}
    for r in done:
        hb = files[r].Get('bh2'); x0 = hb.GetBinCenter(hb.GetMaximumBin())
        fb = ROOT.TF1('fb', 'gaus', x0 - 800, x0 + 800); hb.Fit(fb, 'QR0')
        bh2pk[r] = fb.GetParameter(1)
    bh2ref = statistics.median([bh2pk[r] for r in done])
    for r in done:
        dm, dt = [], []
        for s in range(NSEG):
            for u in (0, 1):
                R = res[s, u]
                hm = files[r].Get(f'm{s}_{u}'); ht = files[r].Get(f't{s}_{u}')
                if hm.GetEntries() > 400 and R['mip'] == R['mip']:
                    m, _, _ = fit_mip(hm, a0[(s, u)][0])
                    if m == m:
                        dm.append((m - a0[(s, u)][0]) / (R['mip'] - R['ped']))
                if ht.GetEntries() > 200 and R['tpk'] == R['tpk']:
                    p, _, _ = fit_tdc(ht, TWIN)
                    if p == p:
                        dt.append((p - R['tpk']) * abs(GAIN_T))
        stab[r] = (statistics.median(dm) if dm else float('nan'), statistics.median(dt) if dt else float('nan'),
                   len(dm), len(dt), (bh2pk[r] - bh2ref) * abs(GAIN_T))
    with open(f'{HERE}/result/htof_param_{tag}_runs.tsv', 'w') as o:
        o.write('run\tmip_rel_median\ttdc_shift_median_ns\tn_ch_mip\tn_ch_tdc\tbh2_shift_ns\n')
        for r in done:
            o.write(f'{r}\t{stab[r][0]:.4f}\t{stab[r][1]:.4f}\t{stab[r][2]}\t{stab[r][3]}\t{stab[r][4]:.4f}\n')
    plot(tag, label, res, a0, t0, C, tot, stab)


def plot(tag, label, res, a0, t0, C, tot, stab):
    for a in 'XY':
        ROOT.gStyle.SetLabelFont(132, a); ROOT.gStyle.SetTitleFont(132, a)
    ROOT.gStyle.SetTitleFont(132, ''); ROOT.gStyle.SetLegendFont(132); ROOT.gStyle.SetPaperSize(20, 20)
    c = ROOT.TCanvas('c', '', 800, 800); pages, keep = [], []
    pre = f'{HERE}/result/htof_param_{tag}'

    def page():
        e = f'{pre}_{len(pages):03d}.eps'; c.Print(e); pages.append(e)
    col = {0: ROOT.kBlue, 1: ROOT.kRed, 2: ROOT.kGreen + 2}
    for name, yt, lo, hi, fd, fr in (
            ('pedestal', 'pedestal [ADC]', 0, 800, lambda r: r['ped'], lambda s, u: a0[(s, u)][0]),
            ('MIP - pedestal', 'MIP - pedestal [ADC]', 0, 1400, lambda r: r['mip'] - r['ped'],
             lambda s, u: a0[(s, u)][1] - a0[(s, u)][0]),
            ('TDC offset', 'offset - 7#times10^{5} [ch]', -12000, 24000, lambda r: r['tpk'] - C - 7e5,
             lambda s, u: t0[(s, u)][0] - 7e5)):
        c.Clear(); c.SetLeftMargin(0.17); c.SetRightMargin(0.04)
        frm = c.DrawFrame(-1, lo, 34, hi, f'HTOF {name}: {label} vs HodoParam_0;segment;{yt}')
        frm.GetYaxis().SetTitleOffset(1.5); frm.GetYaxis().SetNoExponent()
        lg = ROOT.TLegend(0.16, 0.74, 0.62, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetNColumns(2)
        for u in range(3):
            gd, gp = ROOT.TGraph(), ROOT.TGraph()
            for s in range(NSEG):
                v = fd(res[s, u])
                if v == v:
                    gd.AddPoint(s + 0.2 * (u - 1), v)
                gp.AddPoint(s + 0.2 * (u - 1), fr(s, u))
            gd.SetMarkerStyle(20); gd.SetMarkerSize(0.8); gd.SetMarkerColor(col[u])
            gp.SetMarkerStyle(24); gp.SetMarkerSize(0.8); gp.SetMarkerColor(col[u])
            gd.Draw('P'); gp.Draw('P'); keep += [gd, gp]
            lg.AddEntry(gd, f'{UD[u]}, this fit', 'p'); lg.AddEntry(gp, f'{UD[u]}, HodoParam_0', 'p')
        lg.Draw(); keep.append(lg); page()
    # raw TDC peak vs the USER HTOF_TDC window
    c.Clear()
    frm = c.DrawFrame(-1, 685, 34, 725, f'HTOF raw TDC peak of TPC-matched #pi ({label});segment;TDC [10^{{3}} ch]')
    frm.GetYaxis().SetTitleOffset(1.5)
    lg = ROOT.TLegend(0.16, 0.76, 0.6, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
    for u in range(3):
        g = ROOT.TGraphErrors()
        for s in range(NSEG):
            r = res[s, u]
            if r['tpk'] == r['tpk']:
                g.SetPoint(g.GetN(), s + 0.2 * (u - 1), r['tpk'] / 1e3); g.SetPointError(g.GetN() - 1, 0, r['tsig'] / 1e3)
        g.SetMarkerStyle(20); g.SetMarkerSize(0.7); g.SetMarkerColor(col[u]); g.SetLineColor(col[u]); g.Draw('P')
        lg.AddEntry(g, f'{UD[u]}: peak #pm #sigma', 'pe'); keep.append(g)
    ls = [ROOT.TLine(-1, y / 1e3, 34, y / 1e3) for y in TWIN]
    for l in ls:
        l.SetLineColor(ROOT.kBlack); l.SetLineWidth(2); l.SetLineStyle(2); l.Draw()
    ls2 = [ROOT.TLine(-1, y / 1e3, 34, y / 1e3) for y in SWIN]
    for l in ls2:
        l.SetLineColor(ROOT.kGreen + 2); l.SetLineWidth(2); l.SetLineStyle(3); l.Draw()
    lg.AddEntry(ls[0], 'USER HTOF_TDC (U, D)', 'l'); lg.AddEntry(ls2[0], 'S window', 'l')
    lg.Draw(); keep += [ls, ls2, lg]; page()
    # stability vs run
    runs = sorted(stab)
    for q, yt, lo, hi, ttl in ((0, 'MIP (run) / MIP (all runs)', 0.8, 1.2, 'MIP of each run'),
                               (1, 'TDC peak shift [ns]', -2, 2, 'TDC peak of each run')):
        c.Clear(); c.SetBottomMargin(0.14)
        frm = ROOT.TH1D(f'fs{q}', f'HTOF {ttl}, median over U/D channels ({label});;{yt}', len(runs), -0.5, len(runs) - 0.5)
        for i, r in enumerate(runs):
            frm.GetXaxis().SetBinLabel(i + 1, str(r))
        frm.GetXaxis().LabelsOption('v'); frm.GetXaxis().SetLabelSize(0.03 if len(runs) < 30 else 0.02)
        frm.SetMinimum(lo); frm.SetMaximum(hi); frm.GetYaxis().SetTitleOffset(1.5); frm.SetLineWidth(0); frm.Draw('HIST'); keep.append(frm)
        g = ROOT.TGraph()
        for i, r in enumerate(runs):
            if stab[r][q] == stab[r][q]:
                g.AddPoint(i, stab[r][q])
        g.SetMarkerStyle(20); g.Draw('P'); keep.append(g)
        l = ROOT.TLine(-0.5, 1 - q, len(runs) - 0.5, 1 - q); l.SetLineStyle(2); l.Draw(); keep.append(l)
        if q == 1:
            gb, gd = ROOT.TGraph(), ROOT.TGraph()
            for i, r in enumerate(runs):
                gb.AddPoint(i, stab[r][4])
                if stab[r][1] == stab[r][1]:
                    gd.AddPoint(i, stab[r][1] - stab[r][4])
            gb.SetMarkerStyle(24); gb.SetMarkerColor(ROOT.kBlue); gb.Draw('P')
            gd.SetMarkerStyle(21); gd.SetMarkerColor(ROOT.kRed); gd.SetMarkerSize(0.8); gd.Draw('P')
            lg = ROOT.TLegend(0.16, 0.76, 0.6, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
            lg.AddEntry(g, 'HTOF (median of U/D channels)', 'p'); lg.AddEntry(gb, 'BH2 raw TDC peak', 'p')
            lg.AddEntry(gd, 'HTOF - BH2', 'p'); lg.Draw(); keep += [gb, gd, lg]
        page()
    # pion selection pages (htof-pion-sel.py, same runs), before the fits per segment
    psel = f'{HERE}/result/htof_pion_sel_{tag}.pdf'
    if os.path.exists(psel):
        pages.append(psel)
    # fits per segment: rows U, D, S; columns pedestal, MIP, TDC
    c.SetBottomMargin(0.10)
    for s in range(NSEG):
        c.Clear(); c.Divide(3, 3, 0.002, 0.002)
        for u in range(3):
            r = res[s, u]
            for k, q in enumerate('pmt'):
                pad = c.cd(3 * u + k + 1); pad.SetLeftMargin(0.19); pad.SetRightMargin(0.03); pad.SetBottomMargin(0.13)
                src = r['hmf'] if q == 'm' and r['hmf'] else tot[q, s, u]
                h = src.Clone(f'd{q}{s}{u}'); h.SetLineColor(ROOT.kBlack)
                if q == 'p':
                    h.GetXaxis().SetRangeUser(r['ped'] - 30, r['ped'] + 30); pad.SetLogy()
                    h.SetTitle(f'seg {s} {UD[u]} pedestal {r["ped"]:.1f} (#sigma {r["sped"]:.1f});ADC;Counts'); fn = r['fp']
                elif q == 'm':
                    p0 = a0[(s, u)][0]; w = r['mip0'] - p0 if r['mip0'] == r['mip0'] else 400
                    h.GetXaxis().SetRangeUser(p0 - 50, p0 + 4.5 * w); h.GetXaxis().SetNoExponent(); h.GetXaxis().SetNdivisions(505)
                    h.SetTitle(f'seg {s} {UD[u]} MIP {r["mip"]:.0f} ({r["nm"]} #pi);ADC (path corr.);Counts'); fn = r['fm']
                else:
                    h.GetXaxis().SetRangeUser(*((684000, 706000) if u == 2 else (700000, 722000)))
                    h.GetXaxis().SetNdivisions(504); h.GetXaxis().SetNoExponent()
                    h.SetTitle(f'seg {s} {UD[u]} TDC peak {r["tpk"]:.0f};TDC [ch];Counts'); fn = r['ft']
                for ax in (h.GetXaxis(), h.GetYaxis()):
                    ax.SetLabelSize(0.055); ax.SetTitleSize(0.055)
                h.GetYaxis().SetTitleOffset(1.6)
                h.Draw('hist')
                if fn:
                    fn.SetLineColor(ROOT.kRed); fn.SetLineWidth(2); fn.Draw('same')
                keep += [h]
        ROOT.gStyle.SetTitleFontSize(0.07); page()
    subprocess.run(['gs', '-q', '-dNOPAUSE', '-dBATCH', '-dEPSCrop', '-dAutoRotatePages=/None', '-sDEVICE=pdfwrite',
                    f'-sOutputFile={pre}.pdf'] + pages, check=True)
    for e in pages:
        if e.endswith('.eps'):
            os.remove(e)
    print(f'{pre}.pdf')


if __name__ == '__main__':
    main()
