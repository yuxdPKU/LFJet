"""Plot the central JC ratios and the conditional migration matrices."""
from pathlib import Path
import csv,array,math
import ROOT as R
R.gROOT.SetBatch(True)
if R.gStyle.GetName()!='sPHENIX':
    if not hasattr(R,'SetsPhenixStyle'):R.gROOT.LoadMacro(str(Path(__file__).resolve().parents[1]/'style/sPhenixStyle.C'))
    R.SetsPhenixStyle()
R.gStyle.SetOptStat(0);R.gStyle.SetOptTitle(0);R.gStyle.SetEndErrorSize(2)
def rows(n):return [a for a in csv.DictReader(open(n+'.csv'))if a['cone']=='in_jet']
data=rows('ratios');ms=rows('responses')
jets=['gt5','5_7','7_10','10_15','15_20','gt20']
labels=['> 5','5#minus7','7#minus10','10#minus15','15#minus20','> 20']
def col(c):return R.TColor.GetColor(c)
ink=col('#12283B');red=col('#A30C30');blue=col('#155E99');teal=col('#007568')
def text(x,y,t,size,al=12,font=42):
    b=R.TLatex();b.SetNDC();b.SetTextAlign(al);b.SetTextSize(size);b.SetTextFont(font);b.SetTextColor(ink);keep.append(b.DrawLatex(x,y,t))
def canvas(n):
    c=R.TCanvas(n,n,3000,1840);c.SetCanvasSize(3000,1840)
    text(.032,.96,'#it{#bf{sPHENIX}} Internal',.031)
    text(.97,.96,'p+p, #sqrt{s} = 200 GeV    JC, R = 0.4, |#eta_{jet}| #leq 0.7',.027,32)
    return c
def pad(c,n,i):
    c.cd();j=i%3;k=i//3
    p=R.TPad(n+str(i),'',j/3,.44*(1-k), (j+1)/3,.44*(2-k))
    p.Draw();p.cd();p.SetTicks(1,1);p.SetLeftMargin(.155);p.SetRightMargin(.034);p.SetTopMargin(.10);p.SetBottomMargin(.16);keep.append(p)
    return p
keep=[]
c=canvas('JC_momentum')
text(.033,.91,'Before #Xi subtraction   |   UE retained   |   Statistical errors',.022)
for i,j in enumerate(jets):
    p=pad(c,'jc',i)
    h=p.DrawFrame(.465,-1.4 if i==5 else -.16,5.04,1.56 if i==5 else 1.15)
    keep.append(h)
    for ax,title in [(h.GetXaxis(),'#it{p}_{T}^{V^{0}} [GeV]'),(h.GetYaxis(),'(#Lambda + #bar{#Lambda}) / (2K^{0}_{S})')]:
        ax.SetTitle(title);ax.CenterTitle();ax.SetLabelSize(.041);ax.SetTitleSize(.049);ax.SetTitleOffset(1.28);ax.SetNdivisions(505)
    text(.16,.957,'#it{p}_{T}^{jet} '+labels[i]+' GeV'+('   (sum of yields)' if i==0 else '   (weak fit)' if i==5 else ''),.048,12,62)
    d=[a for a in data if a['jet']==j]
    if i==0:
        c.cd();leg=R.TLegend(.49,.883,.98,.938);leg.SetNColumns(3);leg.SetFillStyle(0);leg.SetLineWidth(0);leg.SetTextSize(.023);leg.SetMargin(.18);p.cd()
    for t,(key,color,m,title) in enumerate([('raw',ink,25,'Raw'),('eff',blue,24,'Efficiency + BR'),('unfold',red,20,'Unfolded + BR')]):
        g=R.TGraphErrors()
        for l,a in enumerate(d):
            g.SetPoint(l,(float(a['lo'])+float(a['hi']))/2+.047*(t-1),float(a[key]))
            g.SetPointError(l,0,float(a[key+'_se']))
        g.SetMarkerStyle(m);g.SetMarkerColor(color);g.SetLineColor(color);g.SetLineWidth(1);g.SetMarkerSize(1.95);g.Draw('P SAME');keep.append(g)
        if i==0:leg.AddEntry(g,title,'p')
    p.RedrawAxis()
c.cd();leg.Draw();c.Print('JC_momentum.pdf');c.Print('JC_momentum.png');c.Close()
R.gStyle.SetPalette(R.kBird);R.gStyle.SetPaintTextFormat('.1f')
for sp,title in [('Kshort','K^{0}_{S}'),('LambdaSum','#Lambda and #bar{#Lambda} average')]:
    keep=[];c=canvas(sp)
    text(.033,.908,title+'    |    P(reco bin | selected, truth bin) [%]    |    Tracking embedding',.025)
    for j in range(5):
        p=pad(c,sp,j);p.SetRightMargin(.15)
        text(.16,.957,'#it{p}_{T}^{jet} '+labels[j+1]+' GeV',.048,12,62)
        h=R.TH2D('matrix'+sp+str(j),'',8,0,8,8,0,8);keep.append(h)
        h.SetMinimum(0);h.SetMaximum(100);h.SetMarkerSize(1.58)
        for a in ms:
            if a['jet']==jets[j+1]and a['species']==sp:h.SetBinContent(int(a['truth_bin']),int(a['reco_bin']),100*float(a['conditional']))
        for ax,lab in [(h.GetXaxis(),'Truth #it{p}_{T} [GeV]'),(h.GetYaxis(),'Reco #it{p}_{T} [GeV]')]:
            ax.SetTitle(lab);ax.CenterTitle();ax.SetTitleOffset(1.25);ax.SetTitleSize(.047);ax.SetLabelSize(.038)
            for k,b in enumerate(['0.5','0.8','1.1','1.4','1.8','2.2','3','4','5']):ax.SetBinLabel(k+1,b) if k<8 else None
        h.Draw('COLZ TEXT');p.RedrawAxis()
    pad(c,sp,5)
    text(.07,.77,'Reading the matrices',.057,12,62)
    for i,t in enumerate(['Labels show the lower bin edges.','The last bin ends at 5 GeV.','Each selected truth column sums to 100%.','The inversion uses the full response,','including reconstruction losses.','No external truth bins enter this test.']):
        text(.07,.645-i*.095,t,.041)
    c.Print(sp+'.pdf');c.Print(sp+'.png');c.Close()
