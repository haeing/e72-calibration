#!/usr/bin/env python3
# Figures of the HTOF calibration pion sample (DstTPCHelixHTOF tracks):
#   HTOF match: helix extrapolated to HTOF beyond the vertex, HTOF cluster within -3..30 ns of time0
#               on the same or an adjacent segment (same first, then closest in time); the segment must
#               have an HTOF hit (match_hit_seg >= 0) and a valid incidence angle
#   pion:       TPC dE/dx within -2 to +1.5 sigma of the pion band fitted in the data of the beam time
#               (result/dedx_pion_band_<tag>.json, tpc-calib/htof-adc/dedx-pion-band.py); the analyzer PID
#               word 1 is shown for comparison only (it expects the band at the wrong dE/dx scale)
#   used (htof-param.py): pions not beam / accidental with 0.3 < p < 0.8 GeV/c
# Pages: TPC dE/dx vs q p of matched tracks and of the pions; momentum of the pions (beam / other, cut);
# momentum vs segment (non-beam); HTOF dE (path-length corrected, new HodoParam) vs momentum with the
# most probable value per slice and the pion Bethe-Bloch ratio dE/dx(p) / dE/dx(min); incidence angle
# of the used pions; pions per segment (PID, non-beam, used).
#   python3 htof-pion-sel.py <tag> "<label>" <dir>[,<dir>...] <run> [run ...]
import math, os, subprocess, sys
import ROOT

HERE = os.path.dirname(os.path.abspath(__file__))


def bb(p, m=0.13957):
    # Bethe-Bloch with the Sternheimer density effect, polystyrene (PDG: I 68.7 eV, C 3.2999,
    # x0 0.1647, x1 2.5031, a 0.1645, k 3.2224), relative units
    bg = p / m; b2 = bg * bg / (1 + bg * bg); me, I = 0.511e-3, 68.7e-9
    tmax = 2 * me * bg * bg / (1 + 2 * math.sqrt(1 + bg * bg) * me / m + (me / m) ** 2)
    x = math.log10(bg)
    d = 0. if x < 0.1647 else (2 * math.log(10) * x - 3.2999 + (0.1645 * (2.5031 - x) ** 3.2224 if x < 2.5031 else 0.))
    return (0.5 * math.log(2 * me * bg * bg * tmax / (I * I)) - b2 - d / 2) / b2


BBMIN = min(bb(0.05 + 0.002 * i) for i in range(5000))


def bb_ratio(p):
    return bb(p) / BBMIN


def main():
    tag, label, dirs, runs = sys.argv[1], sys.argv[2], sys.argv[3].split(','), sys.argv[4:]
    ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetPaperSize(20, 20)
    for a in 'XYZ':
        ROOT.gStyle.SetLabelFont(132, a); ROOT.gStyle.SetTitleFont(132, a)
    ROOT.gStyle.SetTitleFont(132, ''); ROOT.gStyle.SetLegendFont(132); ROOT.gStyle.SetPalette(ROOT.kBird)
    t = ROOT.TChain('htof')
    for r in runs:
        for d in dirs:
            f = f'{d}/run{int(r):05d}_DstTPCHelixHTOF.root'
            if os.path.exists(f):
                t.Add(f); break
    ped, mip = {}, {}
    for l in open(f'{HERE}/result/HodoParam_htof_{tag}'):
        x = l.split()
        if len(x) == 7 and x[0] == '5' and x[3] == '0':
            ped[int(x[2]), int(x[4])] = float(x[5]); mip[int(x[2]), int(x[4])] = float(x[6])
    # dE in MIP units of the matched segment (U, D geometric mean), path-length corrected
    ROOT.gInterpreter.Declare('double htofPed[34][2]; double htofMip[34][2];')
    for (s, u), v in ped.items():
        if u < 2:
            ROOT.gInterpreter.ProcessLine(f'htofPed[{s}][{u}]={v}; htofMip[{s}][{u}]={mip[s, u]};')
    ROOT.gInterpreter.Declare('''
    double htofDe(double seg, double au, double ad, double c) {
      if (!(seg >= 0) || !(c > 0)) return -1;
      int s = (int)std::lround(seg);
      double eu = (au - htofPed[s][0]) / (htofMip[s][0] - htofPed[s][0]);
      double ed = (ad - htofPed[s][1]) / (htofMip[s][1] - htofPed[s][1]);
      if (eu <= 0 || ed <= 0) return 0;
      return std::sqrt(eu * ed) * c;
    }''')
    m = 'match_hit_seg>=0 && extrap_cos_incidence>0'
    import json
    bd = json.load(open(f'{HERE}/result/dedx_pion_band_{tag}.json'))
    arr = lambda a: '{' + ','.join(f'{x:.5f}' for x in a) + '}'
    ROOT.gInterpreter.Declare(f'''
    bool htofBand_{tag}(double p, double de) {{
      const double ps[] = {arr(bd['p'])}, ms[] = {arr(bd['mean'])}, ws[] = {arr(bd['sigma'])};
      const int n = {len(bd['p'])};
      int i = 1; while (i < n - 1 && ps[i] < p) ++i;
      double f = (p - ps[i - 1]) / (ps[i] - ps[i - 1]);
      double m = ms[i - 1] + f * (ms[i] - ms[i - 1]), w = ws[i - 1] + f * (ws[i] - ws[i - 1]);
      return de > m + ({bd['nsig'][0]}) * w && de < m + ({bd['nsig'][1]}) * w;
    }}''')
    pi = m + f' && htofBand_{tag}(mom0, dEdx)'
    nb = pi + ' && is_beam!=1 && is_accidental!=1'
    sel = nb + ' && mom0>0.3 && mom0<0.8'  # sample of htof-param.py (MIP and TDC)
    c = ROOT.TCanvas('c', '', 800, 800); c.SetRightMargin(0.13); c.SetLeftMargin(0.14); pages, keep = [], []

    def page():
        e = f'{HERE}/result/htof_pion_sel_{tag}_{len(pages)}.eps'; c.Print(e); pages.append(e)
    # selection flow: tracks left after each requirement
    c.Clear(); c.SetLogy()
    steps = (('HTOF match', m), ('dE/dx pion band', pi), ('not beam / accidental', nb), ('0.3 < p < 0.8 GeV/c', sel))
    hf = ROOT.TH1D('flow', f'Pion selection: tracks after each requirement ({label});;Tracks', len(steps), 0, len(steps))
    for i, (nm, cut) in enumerate(steps):
        hf.SetBinContent(i + 1, t.GetEntries(cut)); hf.GetXaxis().SetBinLabel(i + 1, nm)
    hf.GetXaxis().SetLabelSize(0.045); hf.SetFillColor(ROOT.kAzure - 9); hf.SetMinimum(hf.GetMinimum() / 5)
    hf.SetMaximum(hf.GetMaximum() * 3); hf.Draw('hist'); keep.append(hf); page(); c.SetLogy(0)
    # TPC dE/dx vs q p with the pion PID window (edges of the PID-word-1 region per q p slice) and the
    # momentum cut; the PID window is Kinematics::HypTPCdEdxPID (|n sigma_pi| < 3, outside the K band
    # |n sigma_K| < 2, below the proton bound n sigma_p > -1, not an electron)
    # pion band lines (mean and the used n-sigma edges) for both charges
    def window(z):
        gs = []
        for sign in (-1, 1):
            for k, sty in ((0., 1), (bd['nsig'][0], 2), (bd['nsig'][1], 2)):
                g = ROOT.TGraph()
                for p_, m_, w_ in zip(bd['p'], bd['mean'], bd['sigma']):
                    g.AddPoint(sign * p_, m_ + k * w_)
                g.Sort(); g.SetLineColor(ROOT.kRed); g.SetLineStyle(sty); g.SetLineWidth(2); gs.append(g)
        keep.extend(gs); return gs
    for k, (cut, name, z) in enumerate(((m, 'HTOF-matched tracks', 300), (m, 'HTOF-matched tracks, zoom', 60))):
        c.Clear(); c.SetLogz()
        h = ROOT.TH2D(f'de{k}', f'TPC dE/dx vs q p, {name} ({label});q p [GeV/c];TPC dE/dx [arb.]',
                      240, -1.2, 1.2, 200, 0, z)
        t.Draw(f'dEdx:charge*mom0>>de{k}', cut, 'goff'); h.Draw('colz')
        gs = window(z)
        for g in gs:
            g.Draw('L')
        lines = []
        for x in (-0.8, -0.3, 0.3, 0.8):
            l = ROOT.TLine(x, 0, x, z); l.SetLineColor(ROOT.kBlack); l.SetLineStyle(3); l.SetLineWidth(2); l.Draw(); lines.append(l)
        lg = ROOT.TLegend(0.16, 0.78, 0.70, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
        lg.AddEntry(gs[0], 'pion band mean (data fit)', 'l')
        lg.AddEntry(gs[1], f'used: {bd["nsig"][0]:+.1f} to {bd["nsig"][1]:+.1f} #sigma', 'l')
        lg.AddEntry(lines[0], 'used: 0.3 < |p| < 0.8 GeV/c', 'l')
        lg.Draw(); keep += [h, lg] + lines; page()
    c.Clear(); c.SetLogz()
    h = ROOT.TH2D('deu', f'TPC dE/dx vs q p, used pions ({label});q p [GeV/c];TPC dE/dx [arb.]', 240, -1.2, 1.2, 200, 0, 60)
    t.Draw('dEdx:charge*mom0>>deu', sel, 'goff'); h.Draw('colz')
    for g in window(60):
        g.Draw('L')
    keep.append(h); page()
    # analyzer PID word 1, for comparison (not used)
    c.Clear(); c.SetLogz()
    h = ROOT.TH2D('deo', f'TPC dE/dx vs q p, analyzer PID word 1 (not used) ({label});q p [GeV/c];TPC dE/dx [arb.]', 240, -1.2, 1.2, 200, 0, 60)
    t.Draw('dEdx:charge*mom0>>deo', m + ' && pid==1', 'goff'); h.Draw('colz')
    for g in window(60):
        g.Draw('L')
    keep.append(h); page()
    # HTOF match time window
    c.Clear(); c.SetLogz(0); c.SetLogy()
    # ctof_htof is stored only for tracks with a beam / vertex time (TOF stage); the match itself uses the window
    h = ROOT.TH1D('ct', f'HTOF cluster time - time0, matched tracks with a TOF value ({label});ctof [ns];Tracks', 200, -10, 40)
    t.Draw('ctof_htof>>ct', m, 'goff'); h.SetLineWidth(2); h.Draw('hist')
    lw = []
    for x in (-3, 30):
        l = ROOT.TLine(x, 0.5, x, h.GetMaximum()); l.SetLineStyle(2); l.SetLineWidth(2); l.SetLineColor(ROOT.kBlue); l.Draw(); lw.append(l)
    lg = ROOT.TLegend(0.45, 0.78, 0.88, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0)
    lg.AddEntry(h, 'HTOF-matched tracks', 'l'); lg.AddEntry(lw[0], 'match window -3 to 30 ns', 'l'); lg.Draw()
    keep += [h, lg] + lw; page(); c.SetLogy(0)
    c.SetLogz(0); c.Clear(); c.SetLogy()
    hb = ROOT.TH1D('pb', f'Momentum of the pions ({label});p [GeV/c];Tracks', 120, 0, 1.2)
    ho = ROOT.TH1D('po', '', 120, 0, 1.2)
    t.Draw('mom0>>pb', pi + ' && (is_beam==1 || is_accidental==1)', 'goff'); t.Draw('mom0>>po', nb, 'goff')
    ho.SetLineColor(ROOT.kBlack); hb.SetLineColor(ROOT.kRed); ho.SetLineWidth(2); hb.SetLineWidth(2)
    ho.SetTitle(hb.GetTitle()); ho.GetXaxis().SetTitle('p [GeV/c]'); ho.GetYaxis().SetTitle('Tracks')
    ho.SetMinimum(1); ho.SetMaximum(max(ho.GetMaximum(), hb.GetMaximum()) * 3); ho.Draw('hist'); hb.Draw('hist same')
    lc = ROOT.TLine(0.3, 1, 0.3, ho.GetMaximum()); lc.SetLineColor(ROOT.kBlue); lc.SetLineWidth(2); lc.SetLineStyle(2); lc.Draw()
    lg = ROOT.TLegend(0.50, 0.76, 0.86, 0.88); lg.SetBorderSize(0); lg.SetFillStyle(0)
    lg.AddEntry(ho, 'not beam (used)', 'l'); lg.AddEntry(hb, 'beam or accidental (not used)', 'l')
    lg.AddEntry(lc, 'p > 0.3 GeV/c (used)', 'l'); lg.Draw()
    keep += [hb, ho, lg, lc]; page()
    c.SetLogy(0); c.Clear(); c.SetLogz()
    h = ROOT.TH2D('ps', f'Momentum of the non-beam pions vs matched segment ({label});segment;p [GeV/c]', 34, -0.5, 33.5, 120, 0, 1.2)
    t.Draw('mom0:match_hit_seg>>ps', nb, 'goff'); h.Draw('colz')
    lc2 = ROOT.TLine(-0.5, 0.3, 33.5, 0.3); lc2.SetLineColor(ROOT.kBlue); lc2.SetLineWidth(2); lc2.SetLineStyle(2); lc2.Draw(); keep.append(lc2)
    pr = h.ProfileX('psx', 1, -1, 's'); keep += [h]
    # median per segment
    gm = ROOT.TGraph()
    for b in range(1, 35):
        sl = h.ProjectionY(f'sl{b}', b, b)
        if sl.GetEntries() > 10:
            import array
            q, pr_ = array.array('d', [0.]), array.array('d', [0.5]); sl.GetQuantiles(1, q, pr_)
            gm.AddPoint(b - 1, q[0])
    gm.SetMarkerStyle(20); gm.SetMarkerColor(ROOT.kRed); gm.Draw('P'); keep.append(gm)
    lg = ROOT.TLegend(0.55, 0.82, 0.86, 0.88); lg.SetBorderSize(0); lg.SetFillStyle(0)
    lg.AddEntry(gm, 'median p', 'p'); lg.Draw(); keep.append(lg); page()
    # HTOF dE vs momentum
    c.Clear(); c.SetLogz()
    h = ROOT.TH2D('dep', f'HTOF dE of the non-beam pions vs p ({label}, new HodoParam);p [GeV/c];HTOF dE [MIP] (path corr.)',
                  120, 0, 1.2, 150, 0, 4)
    t.Draw('htofDe(match_hit_seg,htof_adc_u,htof_adc_d,extrap_cos_incidence):mom0>>dep', nb, 'goff'); h.Draw('colz')
    gb = ROOT.TGraph()
    for i in range(50, 1200, 5):
        gb.AddPoint(i / 1000., bb_ratio(i / 1000.))
    gb.SetLineColor(ROOT.kRed); gb.SetLineWidth(2); gb.Draw('L')
    prx = ROOT.TGraph()  # most probable dE per momentum slice (Landau fit around the maximum)
    for b in range(4, 121, 2):
        sl = h.ProjectionY(f'dsl{b}', b, b + 1)
        if sl.GetEntries() < 200:
            continue
        sl.GetXaxis().SetRangeUser(0.2, 4); x0 = sl.GetBinCenter(sl.GetMaximumBin()); sl.GetXaxis().SetRange()
        fl = ROOT.TF1('fl', 'landau', 0.65 * x0, 1.7 * x0); sl.Fit(fl, 'QR0N')
        prx.AddPoint(h.GetXaxis().GetBinUpEdge(b), fl.GetMaximumX(0.3 * x0, 3 * x0))
    prx.SetMarkerStyle(20); prx.SetMarkerSize(0.7); prx.SetMarkerColor(ROOT.kBlack); prx.Draw('P')
    lg = ROOT.TLegend(0.45, 0.78, 0.86, 0.88); lg.SetBorderSize(0); lg.SetFillStyle(0)
    lg.AddEntry(prx, 'most probable dE', 'p'); lg.AddEntry(gb, 'pion Bethe-Bloch / minimum', 'l'); lg.Draw()
    keep += [h, gb, prx, lg]; page()
    c.Clear(); c.SetLogz(0)
    h = ROOT.TH1D('ci', f'Incidence angle at HTOF, selected pions ({label});|cos #theta_{{inc}}|;Tracks', 100, 0, 1)
    t.Draw('extrap_cos_incidence>>ci', sel, 'goff'); h.SetLineWidth(2); h.Draw('hist'); keep.append(h); page()
    c.Clear(); c.SetLogy()
    ha = ROOT.TH1D('na', f'Pions per segment ({label});segment;Tracks', 34, -0.5, 33.5)
    hn = ROOT.TH1D('nn', '', 34, -0.5, 33.5); hs_ = ROOT.TH1D('ns', '', 34, -0.5, 33.5)
    t.Draw('match_hit_seg>>na', pi, 'goff'); t.Draw('match_hit_seg>>nn', nb, 'goff'); t.Draw('match_hit_seg>>ns', sel, 'goff')
    ha.SetMinimum(100); ha.SetMaximum(ha.GetMaximum() * 5)
    for hh, col in ((ha, ROOT.kGray + 2), (hn, ROOT.kBlack), (hs_, ROOT.kRed)):
        hh.SetLineColor(col); hh.SetLineWidth(2)
    ha.Draw('hist'); hn.Draw('hist same'); hs_.Draw('hist same')
    lg = ROOT.TLegend(0.40, 0.76, 0.86, 0.88); lg.SetBorderSize(0); lg.SetFillStyle(0)
    lg.AddEntry(ha, 'PID pion', 'l'); lg.AddEntry(hn, 'not beam', 'l'); lg.AddEntry(hs_, 'not beam, p > 0.3 GeV/c (used)', 'l'); lg.Draw()
    keep += [ha, hn, hs_, lg]; page(); c.SetLogy(0)
    subprocess.run(['gs', '-q', '-dNOPAUSE', '-dBATCH', '-dEPSCrop', '-dAutoRotatePages=/None', '-sDEVICE=pdfwrite',
                    f'-sOutputFile={HERE}/result/htof_pion_sel_{tag}.pdf'] + pages, check=True)
    for e in pages:
        os.remove(e)
    print(f'result/htof_pion_sel_{tag}.pdf ({len(pages)} pages)')


if __name__ == '__main__':
    main()
