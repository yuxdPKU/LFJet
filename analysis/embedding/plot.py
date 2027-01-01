"""Render five JC pages and a paired contrast in the current output directory."""
from pathlib import Path
import os, numpy as np, math, json, array
import ROOT as R
R.gROOT.SetBatch(True)
if R.gStyle.GetName() != 'sPHENIX':
    if not hasattr(R, 'SetsPhenixStyle'):
        R.gROOT.LoadMacro(str(Path(__file__).resolve().parents[1] / 'style/sPhenixStyle.C'))
    R.SetsPhenixStyle()
assert R.gStyle.GetName() == 'sPHENIX'
R.gStyle.SetOptStat(0)
R.gStyle.SetOptTitle(0)
R.gStyle.SetEndErrorSize(2)
E = np.array([0.5, 0.8, 1.1, 1.4, 1.8, 2.2, 3.0, 4.0, 5.0])
X = (E[:-1] + E[1:]) * 0.5

def clr(h):
    return R.TColor.GetColor(h)
red, blue, teal, orange, black, slate, violet = map(clr, ('#9A0326', '#155DA0', '#007565', '#C25117', '#132634', '#546980', '#75429D'))
ks = 'K^{0}_{S}'
ba = '#Lambda + #bar{#Lambda}'
keep = []

def txt(x, y, t, s=0.045, color=black, align=12, ft=42):
    a = R.TLatex()
    a.SetNDC()
    a.SetTextFont(ft)
    a.SetTextAlign(align)
    a.SetTextColor(color)
    a.SetTextSize(s)
    keep.append(a.DrawLatex(x, y, t))

def canvas(n, w, h):
    c = R.TCanvas('c' + n, '', w, h)
    c.SetCanvasSize(w, h)
    return c

def save(c, s):
    for p in list(c.GetListOfPrimitives()):
        if p.InheritsFrom('TPad'):
            p.cd()
            p.RedrawAxis()
            p.Modified()
            p.Update()
    c.cd()
    c.Modified()
    c.Update()
    for ext in ['png', 'pdf']:
        c.Print(s + '.' + ext)
    ff.cd()
    c.Write(s)
    c.Close()
    keep.clear()

def frame(p, l, r, b, t):
    p.SetLeftMargin(l)
    p.SetRightMargin(r)
    p.SetBottomMargin(b)
    p.SetTopMargin(t)
    p.SetTicks(1, 1)

def ax(h, xx, yy, size=0.054, sz=0.046):
    for a, n, o in [(h.GetXaxis(), xx, 1.11), (h.GetYaxis(), yy, 1.3)]:
        a.SetTitle(n)
        a.SetTitleOffset(o)
        a.SetTitleSize(size)
        a.SetLabelSize(sz)
        a.SetNdivisions(505)
        a.CenterTitle()
d = np.load('points.npz')
v = d['v']
se = d['se']
stat = d['stat']
ff = R.TFile('jet_bins.root', 'RECREATE')
labels = ['5#minus7', '7#minus10', '10#minus15', '15#minus20', '>20']
colors = [blue, red, teal, orange, violet]
markers = [20, 21, 22, 25, 27]

def page(name, panels, sim=True):
    n = len(panels)
    nx = 2 if n == 4 else 3
    c = canvas(name, 3000 if n == 4 else 3450, 2040 if n == 4 else 1180)
    txt(0.027, 0.961, '#it{#bf{sPHENIX}} ' + ('Simulation Internal' if sim else 'Internal'), 0.031 if n == 4 else 0.045)
    txt(0.972, 0.961, 'p+p,  #sqrt{s} = 200 GeV     JC,  R = 0.4,  |#eta_{jet}| #leq 0.7,  #DeltaR < 0.4' + ('     L_{xy} < 4.5 cm' if name[:2] in ('14', '15') else ''), 0.026 if n == 4 else 0.038, black, 32)
    body = R.TPad('panels' + name, '', 0, 0.01, 1, 0.887)
    body.Draw()
    body.cd()
    body.Divide(nx, 2 if n == 4 else 1, 0.002, 0.003)
    keep.append(body)
    graphs = []
    for j, (q, title, ylabel, top, scale) in enumerate(panels):
        pad = body.cd(j + 1)
        frame(pad, 0.155, 0.035, 0.155, 0.085)
        low = 0.935 if q == 0 else 0
        if q >= 11:
            pad.SetLogy()
            low = 0.65
        h = pad.DrawFrame(0.445, low, 5.055, top)
        keep.append(h)
        ax(h, 'Truth #it{p}_{T}^{V^{0}} [GeV]' if q < 11 else '#it{p}_{T}^{V^{0}} [GeV]', ylabel, 0.047, 0.041)
        txt(0.16, 0.96, title, 0.048, black, 12, 62)
        for i in range(5):
            y = v[q, i] * scale if q < 11 else stat[q - 11, i] * 100
            e = se[q, i] * scale if q < 11 else np.zeros(8)
            a = np.isfinite(y)
            x = X + (i - 2) * 0.17 * np.minimum(np.diff(E), 0.6)
            g = R.TGraphErrors(int(a.sum()), array.array('d', x[a]), array.array('d', y[a]), array.array('d', np.zeros(a.sum())), array.array('d', e[a]))
            g.SetName('p%d_j%d' % (j, i))
            g.SetMarkerStyle(markers[i])
            g.SetMarkerSize(2.2)
            g.SetMarkerColor(colors[i])
            g.SetLineColor(colors[i])
            g.SetLineWidth(1)
            g.Draw('P SAME')
            keep.append(g)
            if j == 0:
                graphs.append(g)
        if q == 0:
            txt(0.56, 0.35, 'A/T = 1 by construction', 0.044, slate, 22)
        if q in (12, 13) and (not np.isfinite(stat[1, 4, 4])):
            txt(0.19, 0.2, '>20 GeV: 1.8#minus2.2 bin omitted', 0.034, slate)
        pad.RedrawAxis()
    c.cd()
    txt(0.032, 0.909, '#it{p}_{T}^{jet} [GeV]', 0.026 if n == 4 else 0.037)
    leg = R.TLegend(0.17, 0.881, 0.966, 0.939)
    leg.SetFillStyle(0)
    leg.SetBorderSize(0)
    leg.SetTextFont(42)
    leg.SetTextSize(0.026 if n == 4 else 0.037)
    leg.SetNColumns(5)
    for g, t in zip(graphs, labels):
        leg.AddEntry(g, t, 'p')
    leg.Draw()
    keep.append(leg)
    save(c, name)
b = '(#Lambda + #bar{#Lambda})/2'
page('14_tracking', [(0, 'Mother acceptance  |  Both species', 'A/T', 1.065, 1), (2, ks + '   Two-track reconstruction', 'M/A', 0.68, 1), (3, b + '   Two-track reconstruction', 'M/A', 0.68, 1)])
page('15_silicon_selection', [(q, (ks if q % 2 == 0 else b) + '   ' + ('Silicon matching' if q < 6 else 'Final selection'), 'S/M' if q < 6 else 'K/S', 1.05, 1) for q in range(4, 8)])
page('16_total', [(8, ks + '   Total efficiency', 'Efficiency [%]', 16, 100), (9, b + '   Total efficiency', 'Efficiency [%]', 7.5, 100), (10, 'Efficiency correction factor', '#varepsilon_{K^{0}_{S}} / #varepsilon_{B}', 17, 1)])
page('17_precision', [(11, 'Embedding  |  94 runs', 'Relative statistical error [%]', 160, 1), (12, 'Data fit  |  110 runs', 'Relative statistical error [%]', 160, 1), (13, 'Combined statistical error', 'Relative statistical error [%]', 160, 1)], False)
ff.Close()
import csv
ff = R.TFile('jet_bins.root', 'UPDATE')
rows = list(csv.DictReader(open('differences.csv')))
c = canvas('contrast', 2900, 2040)
txt(0.034, 0.962, '#it{#bf{sPHENIX}} Simulation Internal', 0.031)
txt(0.97, 0.962, 'p+p, #sqrt{s} = 200 GeV    JC,  R = 0.4', 0.026, black, 32)
txt(0.035, 0.912, 'Efficiency difference in percentage points:   10 < #it{p}_{T}^{jet} #leq 15 GeV   minus   5 < #it{p}_{T}^{jet} #leq 7 GeV', 0.027)
body = R.TPad('diff', '', 0, 0, 1, 0.885)
body.Draw()
body.cd()
body.Divide(2, 2, 0.004, 0.003)
for j, (key, title) in enumerate(zip(['pair', 'silicon', 'selection', 'total'], ['Two-track reconstruction', 'Silicon matching', 'Final selection', 'Total efficiency'])):
    pad = body.cd(j + 1)
    frame(pad, 0.16, 0.04, 0.157, 0.087)
    txt(0.16, 0.958, title, 0.045, black, 12, 62)
    vals = []
    for a in ['KS', 'Bavg']:
        t = [r for r in rows if r['jet1'] == '10_15' and r['quantity'] == key + '_' + a]
        t.sort(key=lambda x: float(x['pt'].split('-')[0]))
        vals.append(np.array([[float(r['delta']), float(r['paired_se'])] for r in t]) * 100)
    M = max((np.max(abs(t[:, 0]) + t[:, 1]) for t in vals)) * 1.12
    h = pad.DrawFrame(0.45, -M, 5.05, M)
    keep.append(h)
    ax(h, 'Truth #it{p}_{T}^{V^{0}} [GeV]', '#Delta#varepsilon [percentage points]', 0.044, 0.039)
    ln = R.TLine(0.45, 0, 5.05, 0)
    ln.SetLineStyle(2)
    ln.SetLineColor(slate)
    ln.Draw()
    keep.append(ln)
    l = R.TLegend(0.52, 0.919, 0.96, 0.997)
    l.SetNColumns(2)
    l.SetFillStyle(0)
    l.SetBorderSize(0)
    l.SetTextSize(0.038)
    for i, t in enumerate(vals):
        gr = R.TGraphErrors(8, array.array('d', X + 0.035 * (2 * i - 1)), array.array('d', t[:, 0]), array.array('d', np.zeros(8)), array.array('d', t[:, 1]))
        gr.SetMarkerStyle(20 + i)
        gr.SetMarkerSize(2.3)
        gr.SetLineWidth(1)
        gr.SetMarkerColor([blue, red][i])
        gr.SetLineColor([blue, red][i])
        gr.Draw('P SAME')
        keep.append(gr)
        l.AddEntry(gr, [ks, b][i], 'p')
    l.Draw()
    keep.append(l)
    pad.RedrawAxis()
save(c, 'contrast')
ff.Close()
ff = R.TFile('jet_bins.root', 'UPDATE')
c = canvas('precision_by_jet', 3450, 2020)
txt(0.03, 0.956, '#it{#bf{sPHENIX}} Internal', 0.033)
txt(0.97, 0.956, 'p+p, #sqrt{s} = 200 GeV    JC,  R = 0.4,  |#eta_{jet}| #leq 0.7,  #DeltaR < 0.4', 0.026, black, 32)
body = R.TPad('jetprecision', '', 0, 0.01, 1, 0.91)
body.Draw()
body.cd()
body.Divide(3, 2, 0.001, 0.002)
keep.append(body)
entries = []
np.testing.assert_allclose(stat[2], np.hypot(stat[0], stat[1]), equal_nan=True)
for j, (lo, hi) in enumerate([(5, 7), (7, 10), (10, 15), (15, 20), (20, None)]):
    pad = body.cd(j + 1)
    frame(pad, 0.16, 0.035, 0.161, 0.094)
    pad.SetLogy()
    h = pad.DrawFrame(0.44, 0.62, 5.06, 165)
    keep.append(h)
    ax(h, '#it{p}_{T}^{V^{0}} [GeV]', 'Relative statistical error [%]', 0.05, 0.045)
    label = f'{lo} < #it{{p}}_{{T}}^{{jet}} #leq {hi} GeV' if hi else '#it{p}_{T}^{jet} > 20 GeV'
    txt(0.163, 0.955, label, 0.05, black, 12, 62)
    for i, (color, mark) in enumerate([(teal, 21), (blue, 24), (red, 20)]):
        y = stat[i, j] * 100
        mask = np.isfinite(y)
        x = X + (i - 1) * np.minimum(np.diff(E), 0.6) * 0.245
        assert mask.sum() > 0
        g = R.TGraph(int(mask.sum()), array.array('d', x[mask]), array.array('d', y[mask]))
        g.SetName(f'error_{j}_{i}')
        g.SetLineWidth(1)
        g.SetLineColor(color)
        g.SetMarkerColor(color)
        g.SetMarkerStyle(mark)
        g.SetMarkerSize(2.6)
        g.Draw('P SAME')
        keep.append(g)
        if j == 0:
            entries.append(g)
    pad.RedrawAxis()
body.cd(6)
txt(0.096, 0.852, 'Statistical uncertainty', 0.058, black, 12, 62)
leg = R.TLegend(0.085, 0.46, 0.96, 0.77)
leg.SetTextFont(42)
leg.SetTextSize(0.048)
leg.SetMargin(0.123)
leg.SetBorderSize(0)
leg.SetFillStyle(0)
for g, t in zip(entries, ['Embedding ratio  (94 runs)', 'Data fit ratio  (110 runs)', 'Combined in quadrature']):
    leg.AddEntry(g, t, 'p')
leg.Draw()
keep.append(leg)
if not np.isfinite(stat[1, 4, 4]):
    txt(0.096, 0.335, 'For #it{p}_{T}^{jet} > 20 GeV, the 1.8#minus2.2 GeV', 0.043, slate)
    txt(0.096, 0.261, 'bin has no reliable data fit. Only the', 0.043, slate)
    txt(0.096, 0.187, 'embedding uncertainty is shown there.', 0.043, slate)
save(c, '18_precision_by_jet')
ff.Close()
