#!/usr/bin/env python3
# In-time BAC TDC peak per run, to check that the USER BAC_TDC window (offline BAC veto of the
# K-beam selection, kbeamBacHit) holds in all periods.
#   sample: TRIG-C (trig_pat 18, no BAC veto in the trigger) events with a pion-timed
#           BHT x BH2 pair (|btofAll| < 0.7 ns, BH2 MeanTime in T0_Time) and no true K
#   peak:   Gaussian fit of the BAC TDC (channel with TDC) around the maximum in 690k-730k ch
#           (needs > 30 hits in BAC_TDC; a fit whose mean leaves the fit range is dropped)
# Output: <prefix>.tsv (run, momentum, run list, hits in BAC_TDC, mean, mean error, sigma [ch])
#         <prefix>.root (BAC TDC histogram of each run) and <prefix>.pdf (mean +- sigma and sigma
#         vs run with the BAC_TDC window and the beam momentum, as hodo-btof/result/btof_runs.pdf,
#         then the histogram and fit of each run, nine runs per page).
# Input: K18Tracking outputs (usr/UserK18Tracking.cc) of the runs in hodo-btof/runs.tsv.
#
#   python3 bac-intime-peak.py result/bac_intime_peak [K18Tracking dir]
#   python3 bac-intime-peak.py result/bac_intime_peak --replot   (PDF from the existing .tsv)
import csv, os, subprocess, sys
from multiprocessing import Pool
import ROOT

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, '..', 'hodo-btof', 'runs.tsv')
KDIR = '/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/kbeam'
WIN = (700066., 718849.)  # USER BAC_TDC
BT = [('Nov 2025', 2200, 2900), ('Apr 2026', 3700, 3800), ('Nov 2026', 4200, 4700)]


def fit(arg):
    run, kdir = arg
    ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kError
    f = ROOT.TFile.Open(f'{kdir}/run{run:05d}_K18Tracking.root')
    t = f.Get('k18') if f else None
    if not t:
        return None
    t.SetBranchStatus('*', 0)
    for b in ('trig_pat', 'bacRawTdc', 'kbeamK', 'btofAll', 'btofBh2MeanTime'):
        t.SetBranchStatus(b, 1)
    h = ROOT.TH1D('h', '', 80, 690000, 730000)
    t.Draw('bacRawTdc>>h', 'Sum$(trig_pat==18)>0&&Sum$(abs(btofAll)<0.7&&abs(btofBh2MeanTime)<5)>0'
           '&&kbeamK==0', 'goff')
    n = int(h.Integral(h.FindBin(WIN[0] + 1), h.FindBin(WIN[1] - 1)))
    m = em = s = A = float('nan')
    if n > 30:
        x0 = h.GetBinCenter(h.GetMaximumBin())
        h.Fit('gaus', 'Q0', '', x0 - 3000, x0 + 2500)
        fn = h.GetFunction('gaus')
        A, m, em, s = fn.GetParameter(0), fn.GetParameter(1), fn.GetParError(1), abs(fn.GetParameter(2))
        if not x0 - 3000 < m < x0 + 2500:  # failed fit (mean outside the fit range)
            m = em = s = A = float('nan')
    y = [h.GetBinContent(i) for i in range(1, h.GetNbinsX() + 1)]
    f.Close()
    return run, n, m, em, s, A, y


def main():
    prefix = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == '--replot':
        res = [(int(r['run']), int(r['n_in_window']), float(r['mean']), float(r['mean_err']),
                float(r['sigma'])) for r in csv.DictReader(
                    (l for l in open(prefix + '.tsv') if not l.startswith('#')), delimiter='\t')]
        meta = {int(r['run']): r for r in csv.DictReader(
            (l for l in open(prefix + '.tsv') if not l.startswith('#')), delimiter='\t')}
        plot(prefix, res, meta)
        return
    kdir = sys.argv[2] if len(sys.argv) > 2 else KDIR
    meta = {int(r['run']): r for r in csv.DictReader(
        (l for l in open(RUNS) if not l.startswith('#')), delimiter='\t')}
    runs = [r for r in sorted(meta) if os.path.exists(f'{kdir}/run{r:05d}_K18Tracking.root')]
    with Pool(12) as p:
        out = [x for x in p.map(fit, [(r, kdir) for r in runs]) if x]
    fo = ROOT.TFile(prefix + '.root', 'recreate')
    for run, n, m, em, s, A, y in out:
        h = ROOT.TH1D(f'bac{run:05d}', f'run {run};BAC TDC [ch];Counts', 80, 690000, 730000)
        for i, v in enumerate(y):
            h.SetBinContent(i + 1, v)
        h.Write()
        if A == A:
            g = ROOT.TF1(f'fit{run:05d}', 'gaus', m - 3 * s, m + 3 * s); g.SetParameters(A, m, s); g.Write()
    fo.Close()
    res = [x[:5] for x in out]
    with open(prefix + '.tsv', 'w') as o:
        o.write('# in-time BAC TDC peak of TRIG-C pions (bac-intime-peak.py); USER BAC_TDC '
                f'{WIN[0]:.0f}-{WIN[1]:.0f} ch\nrun\tmom\tlist\tn_in_window\tmean\tmean_err\tsigma\n')
        for run, n, m, em, s in res:
            o.write(f"{run}\t{meta[run]['mom']}\t{meta[run]['list']}\t{n}\t{m:.0f}\t{em:.0f}\t{s:.0f}\n")
    plot(prefix, res, meta)


def plot(prefix, res, meta):
    ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
    for a in 'XY':
        ROOT.gStyle.SetLabelFont(132, a); ROOT.gStyle.SetTitleFont(132, a)
    ROOT.gStyle.SetTitleFont(132, ''); ROOT.gStyle.SetLegendFont(132)
    c = ROOT.TCanvas('c', '', 700, 700)
    c.SetLeftMargin(0.15); c.SetRightMargin(0.04); c.SetTicks(1, 1)
    pages, keep = [], []
    # summary vs run as hodo-btof/btof-runsummary.cc: run axis with the empty runs between the beam
    # times cut out (pieces [w0, w1] stretched by k, break marks), beam momentum as shaded run ranges
    pc = [[2250, 2820, 1., 510, [], 0.], [3770, 3790, 4., 2, [1, -1], 0.], [4280, 4600, 0.7, 504, [1, 3], 0.]]
    gap = 30.
    for i in range(len(pc)):
        pc[i][5] = pc[i - 1][5] + pc[i - 1][2] * (pc[i - 1][1] - pc[i - 1][0]) + gap if i else pc[0][0]
    r0, r1 = pc[0][5], pc[-1][5] + pc[-1][2] * (pc[-1][1] - pc[-1][0])

    def xmap(x):
        i = 0
        while i + 1 < len(pc) and x > 0.5 * (pc[i][1] + pc[i + 1][0]):
            i += 1
        return pc[i][5] + pc[i][2] * (x - pc[i][0])
    ranges = []  # contiguous run ranges of one momentum (a gap of more than 25 runs starts a new one)
    for run in sorted(meta):
        mom = int(meta[run]['mom'])
        if ranges and ranges[-1][0] == mom and run - ranges[-1][2] <= 25:
            ranges[-1][2] = run
        else:
            ranges.append([mom, run, run])
    mcol = {715: '#d6e6f5', 735: '#dcefd6', 755: '#fbe3c8'}
    mbox = {}
    for m_, cc in mcol.items():
        b_ = ROOT.TBox(); b_.SetFillColor(ROOT.TColor.GetColor(cc)); b_.SetLineColor(ROOT.TColor.GetColor(cc))
        mbox[m_] = b_
    c.SetLeftMargin(0.13); c.SetRightMargin(0.05)
    ok = [x for x in res if x[2] == x[2]]
    ROOT.gStyle.SetTitleFontSize(0.045)
    for q, (title, lo, hi) in enumerate([
            (f'In-time BAC TDC peak of TRIG-C pions ({len(ok)} runs);run;BAC TDC [10^{{3}} ch]', 695., 725.),
            (f'In-time BAC TDC peak width ({len(ok)} runs);run;#sigma [10^{{3}} ch]', 0., 4.)]):
        c.Clear()
        fr = ROOT.TH2D(f'fr{q}', title, 10, r0, r1, 10, lo, hi); fr.Draw(); keep.append(fr)
        for mom, a, b in ranges:
            mbox[mom].DrawBox(max(r0, xmap(a - 2.)), lo, min(r1, xmap(b + 2.)), hi)
        ROOT.gPad.RedrawAxis()
        fr.GetXaxis().SetLabelSize(0); fr.GetXaxis().SetTickLength(0)
        dy, dx = 0.02 * (hi - lo), 0.15 * gap
        wb = ROOT.TBox(); wb.SetFillColor(ROOT.kWhite); wb.SetLineColor(ROOT.kWhite); ln = ROOT.TLine()
        for i, (w0, w1, k, nd, hide, x0) in enumerate(pc):
            x1 = x0 + k * (w1 - w0)
            for y in (lo, hi):
                ax = ROOT.TGaxis(x0, y, x1, y, w0, w1, nd, ('' if y == lo else '-U') + ('' if nd > 2 else 'N'))
                ax.SetLabelFont(132); ax.SetLabelSize(0.035); ax.SetNoExponent()
                for h_ in hide:
                    ax.ChangeLabel(h_, -1, 0.)
                ax.Draw(); keep.append(ax)
            if i == len(pc) - 1:
                break
            xb = x1 + 0.5 * gap
            for y in (lo, hi):
                wb.DrawBox(x1 + 0.2 * gap, y - dy, x1 + 0.8 * gap, y + dy)
                for x in (xb - 0.25 * gap, xb + 0.25 * gap):
                    ln.DrawLine(x - dx, y - dy, x + dx, y + dy)
        keep += [wb, ln]
        g = ROOT.TGraphErrors()
        for run, n, m, em, s in ok:
            if q == 0:
                g.SetPoint(g.GetN(), xmap(run), m / 1e3); g.SetPointError(g.GetN() - 1, 0, s / 1e3)
            else:
                g.SetPoint(g.GetN(), xmap(run), s / 1e3)
        g.SetMarkerStyle(20); g.SetMarkerSize(0.6); g.SetMarkerColor(ROOT.kBlack); g.SetLineColor(ROOT.kGray + 2)
        g.Draw('P'); keep.append(g)
        lg = ROOT.TLegend(0.15, 0.80, 0.50, 0.88); lg.SetFillStyle(0); lg.SetBorderSize(0)
        lg.AddEntry(g, 'Gaussian mean #pm #sigma' if q == 0 else 'Gaussian #sigma', 'p' if q else 'pe')
        if q == 0:
            ls = [ROOT.TLine(r0, y / 1e3, r1, y / 1e3) for y in WIN]
            for l in ls:
                l.SetLineColor(ROOT.kRed); l.SetLineWidth(2); l.Draw()
            lg.AddEntry(ls[0], 'USER BAC_TDC', 'l'); keep.append(ls)
        lg.Draw()
        lm = ROOT.TLegend(0.70, 0.76, 0.93, 0.88); lm.SetFillColor(ROOT.kWhite); lm.SetFillStyle(1001); lm.SetBorderSize(0)
        for m_ in (715, 735, 755):
            lm.AddEntry(mbox[m_], f'{m_} MeV/c', 'f')
        lm.Draw(); keep += [lg, lm]
        e = f'{prefix}_{len(pages)}.eps'; c.Print(e); pages.append(e)
    c.SetLeftMargin(0.15); c.SetRightMargin(0.04)
    # histogram and fit of each run, nine per page
    fr_ = ROOT.TFile.Open(prefix + '.root')
    runs = [x[0] for x in res]
    for k in range(0, len(runs), 9):
        c.Clear(); c.Divide(3, 3, 0.002, 0.002); ROOT.gStyle.SetTitleFontSize(0.09)
        for j, run in enumerate(runs[k:k + 9]):
            pad = c.cd(j + 1); pad.SetLeftMargin(0.16); pad.SetRightMargin(0.04); pad.SetBottomMargin(0.14)
            h = fr_.Get(f'bac{run:05d}')
            if not h:
                continue
            h = h.Clone(f'k{run}'); h.GetXaxis().Set(80, 690, 730)
            h.SetTitle(f"run {run} ({meta[run]['list'].replace('E72Physics_', '')});BAC TDC [10^{{3}} ch];Counts")
            h.SetLineColor(ROOT.kBlack); h.GetXaxis().SetNdivisions(505)
            for ax in (h.GetXaxis(), h.GetYaxis()):
                ax.SetLabelSize(0.06); ax.SetTitleSize(0.06)
            h.GetYaxis().SetTitleOffset(1.3); h.SetMaximum(h.GetMaximum() * 1.2); h.SetMinimum(0)
            h.Draw('hist')
            g = fr_.Get(f'fit{run:05d}')
            if g:
                g = ROOT.TF1(f'g{run}', 'gaus', (g.GetParameter(1) - 3 * g.GetParameter(2)) / 1e3,
                             (g.GetParameter(1) + 3 * g.GetParameter(2)) / 1e3)
                f0 = fr_.Get(f'fit{run:05d}')
                g.SetParameters(f0.GetParameter(0), f0.GetParameter(1) / 1e3, f0.GetParameter(2) / 1e3)
                g.SetLineColor(ROOT.kAzure + 1); g.SetLineWidth(2); g.Draw('same')
            for y in WIN:
                l = ROOT.TLine(y / 1e3, 0, y / 1e3, h.GetMaximum()); l.SetLineColor(ROOT.kRed); l.SetLineWidth(2); l.Draw()
                keep.append(l)
            keep += [h, g]
        e = f'{prefix}_{len(pages)}.eps'; c.Print(e); pages.append(e)
    subprocess.run(['gs', '-q', '-dNOPAUSE', '-dBATCH', '-dEPSCrop', '-sDEVICE=pdfwrite',
                    f'-sOutputFile={prefix}.pdf'] + pages, check=True)
    for e in pages:
        os.remove(e)
    print(f'{len(res)} runs -> {prefix}.pdf')


if __name__ == '__main__':
    main()
