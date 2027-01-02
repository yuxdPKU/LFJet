"""Plot the central JC ratios and the conditional migration matrices."""
from pathlib import Path
import csv,array,math,sys
import ROOT as R
R.gROOT.SetBatch(True)
if R.gStyle.GetName()!='sPHENIX':
    if not hasattr(R,'SetsPhenixStyle'):R.gROOT.LoadMacro(str(Path(__file__).resolve().parents[1]/'style/sPhenixStyle.C'))
    R.SetsPhenixStyle()
R.gStyle.SetOptStat(0);R.gStyle.SetOptTitle(0);R.gStyle.SetEndErrorSize(2)
def rows(n):return [a for a in csv.DictReader(open(n+'.csv'))if a['cone']=='in_jet']
data=rows('ratios');ms=rows('responses')
with_xi = '--xi-v1' in sys.argv
xi = {}
if with_xi:
    with open('JC_Xi_v1.csv') as stream:
        for a in csv.DictReader(stream):
            key = a['jet'], float(a['lo']), float(a['hi'])
            assert key not in xi
            xi[key] = a
    assert len(xi) == 40
jets=['5_20' if with_xi else 'gt5','5_7','7_10','10_15','15_20','gt20']
labels=['5#minus20' if with_xi else '> 5','5#minus7','7#minus10','10#minus15','15#minus20','> 20']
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
series = [('raw',ink,25,'Raw'),('eff',blue,24,'Efficiency + BR'),
          ('unfold',teal,22,'Unfolded + BR')]
if with_xi:
    series.append(('xi',red,20,'Unfolded + BR + #Xi correction'))
    text(.032,.912,'UE retained   |   Statistical errors with #Xi factor fixed',.021)
else:
    text(.032,.912,'Before #Xi subtraction   |   UE retained   |   Statistical errors',.021)
used=set()
for i,j in enumerate(jets):
    p=pad(c,'jc',i)
    h=p.DrawFrame(.445,-1.4 if i==5 else -.16,5.06,1.56 if i==5 else 1.15)
    keep.append(h)
    for ax,title in [(h.GetXaxis(),'#it{p}_{T}^{V^{0}} [GeV]'),(h.GetYaxis(),'(#Lambda + #bar{#Lambda}) / (2K^{0}_{S})')]:
        ax.SetTitle(title);ax.CenterTitle();ax.SetLabelSize(.041);ax.SetTitleSize(.049);ax.SetTitleOffset(1.28);ax.SetNdivisions(505)
    title=('#it{p}_{T}^{jet} '+labels[i]+' GeV')
    if i==0: title+='   (inclusive)'
    if i==5: title+='   (weak fit, no #Xi correction)' if with_xi else '   (weak fit)'
    text(.16,.957,title,.046,12,62)
    d=sorted([a for a in data if a['jet']==j],key=lambda a:float(a['lo']))
    assert len(d)==8
    if with_xi and j!='gt20':
        for a in d:
            k=j,float(a['lo']),float(a['hi'])
            v=xi[k]
            assert math.isclose(float(v['before']),float(a['unfold']),rel_tol=1e-10)
            assert math.isclose(float(v['K']),float(a['Kshort_unfold']),rel_tol=1e-10)
            assert math.isclose(float(v['after']),float(v['B_after'])/(2*float(v['K'])),rel_tol=1e-10)
            a['xi'],a['xi_se']=v['after'],v['stat_given_C']
            used.add(k)
    active=series[:3] if j=='gt20' else series
    for t,(key,color,m,title) in enumerate(active):
        g=R.TGraphErrors()
        for l,a in enumerate(d):
            lo,hi=float(a['lo']),float(a['hi'])
            offset=min(.072,(hi-lo)*.205)*(t-(len(active)-1)/2)
            g.SetPoint(l,(lo+hi)/2+offset,float(a[key]))
            g.SetPointError(l,0,float(a[key+'_se']))
        g.SetMarkerStyle(m);g.SetMarkerColor(color);g.SetLineColor(color);g.SetLineWidth(1);g.SetMarkerSize(1.95);g.Draw('P SAME');keep.append(g)
        if i==0:
            c.cd()
            pos=[.465,.55,.679,.805] if with_xi else [.52,.64,.82]
            x=pos[t]
            leg=R.TLegend(x,.886,x+.14,.938)
            leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextSize(.021);leg.SetMargin(.16)
            leg.AddEntry(g,title,'p');leg.Draw();keep.append(leg);p.cd()
    p.RedrawAxis()
assert used==set(xi)
c.cd();c.Modified();c.Update();c.Print('JC_momentum.pdf');c.Print('JC_momentum.png');c.Close()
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
