import ROOT
import argparse

def add_Poisson(hist_in):
    hist_out=hist_in.Clone()
    for k in range(1,hist_in.GetSize()):
        if hist_out.GetBinContent(k)<1:
            hist_out.SetBinContent(k,0.1)
            hist_out.SetBinError(k,1.8)
    return hist_out


def closure_ratio(h_right, h_wrong):
    # non-closure in the fail region, smoothed with a linear fit to right/wrong
    # (bin-by-bin would make the fail Up template identical to data_fail)
    w = h_wrong.Clone("tmp_w")
    w.Scale(h_right.Integral()/(0.0001+w.Integral()))
    r = h_right.Clone("tmp_r")
    r.Divide(w)
    f = ROOT.TF1("f_clo", "pol1", r.GetXaxis().GetXmin(), r.GetXaxis().GetXmax())
    r.Fit(f, "QN0")
    return [f.Eval(r.GetBinCenter(j)) - 1.0 for j in range(1, r.GetNbinsX()+1)]


def apply_closure(h_nom, d, floor=1e-4):
    # Up/Down = nom*(1 +- d), renormalized to nom
    hUp = h_nom.Clone()
    hDown = h_nom.Clone()
    for j in range(1, h_nom.GetNbinsX()+1):
        nom = h_nom.GetBinContent(j)
        hUp.SetBinContent(j, max(nom*(1.0+d[j-1]), floor))
        hDown.SetBinContent(j, max(nom*(1.0-d[j-1]), floor))
    for h in (hUp, hDown):
        h.Scale(h_nom.Integral()/(0.0001+h.Integral()))
    return hUp, hDown


parser = argparse.ArgumentParser()
parser.add_argument('--year')
parser.add_argument('--input', required=False, help='Input ROOT file')
parser.add_argument('--output', required=False, help='Output ROOT file')
options = parser.parse_args()


fin = ROOT.TFile(options.input, "r")
fout = ROOT.TFile(options.output, "recreate")

categories=["stub4_bx1234","stub4_bx123","stub4_bx1122","stub4_bx1112","stub4_bx1222","stub4_bx124","stub3_bx123_fast","stub3_bx123_slow","stub3_bx124_fast","stub3_bx124_slow","stub3_bx112_fast","stub3_bx112_slow","stub3_bx122_fast","stub3_bx122_slow",
       "stub4_bx1122_2tracks","stub4_bx1112_2tracks","stub4_bx1222_2tracks","stub3_bx112_fast_2tracks","stub3_bx112_slow_2tracks","stub3_bx122_fast_2tracks","stub3_bx122_slow_2tracks", ]
# categories=["stub4_bx1234","stub4_bx123","stub4_bx1122","stub4_bx1112","stub4_bx1222","stub4_bx124","stub3_bx123_fast","stub3_bx123_slow","stub3_bx124_fast","stub3_bx124_slow","stub3_bx112_fast","stub3_bx112_slow","stub3_bx122_fast","stub3_bx122_slow",
#        "stub4_bx1122_2tracks","stub4_bx1112_2tracks","stub4_bx1222_2tracks","stub3_bx112_fast_2tracks","stub3_bx112_slow_2tracks","stub3_bx122_fast_2tracks","stub3_bx122_slow_2tracks", "stub3_bx123_fast_2tracks","stub3_bx123_slow_2tracks","stub3_bx124_fast_2tracks","stub3_bx124_slow_2tracks", "stub3_bx124", "stub3_bx123" ]


for categ in categories:

   h_right=add_Poisson(fin.Get(categ).Get("data_obs"))
   h_wrong=add_Poisson(fin.Get(categ+"_wrong").Get("data_obs"))
   h_right_fail=add_Poisson(fin.Get(categ+"_fail").Get("data_obs"))
   h_wrong_fail=add_Poisson(fin.Get(categ+"_wrong_fail").Get("data_obs"))

   # dedicated wrongU/D templates, if present in the input
   has_UD = bool(fin.Get(categ+"_wrongU"))
   if has_UD:
      h_wrongU=fin.Get(categ+"_wrongU").Get("data_obs")
      h_wrongU_fail=fin.Get(categ+"_wrongU_fail").Get("data_obs")
      h_wrongD=fin.Get(categ+"_wrongD").Get("data_obs")
      h_wrongD_fail=fin.Get(categ+"_wrongD_fail").Get("data_obs")

   print(categ," & ",h_right.Integral()/(h_wrong.Integral()+0.0001)," & ",h_right_fail.Integral()/(h_wrong_fail.Integral()+0.0001))
   h_wrong.Scale(h_right.Integral()/(h_wrong.Integral()+0.0001))
   h_wrong_fail.Scale(h_right_fail.Integral()/(h_wrong_fail.Integral()+0.0001))

   # closure: computed once from the fail region, applied to both pass and fail
   d = closure_ratio(h_right_fail, h_wrong_fail)

   if has_UD and h_wrongU.GetEntries()!=h_wrongD.GetEntries():
      h_wrongU.Scale(h_wrong.Integral()/(0.0001+h_wrongU.Integral()))
      h_wrongD.Scale(h_wrong.Integral()/(0.0001+h_wrongD.Integral()))
   else:
      h_wrongU, h_wrongD = apply_closure(h_wrong, d)

   if has_UD and h_wrongU_fail.GetEntries()!=h_wrongD_fail.GetEntries():
      h_wrongU_fail.Scale(h_wrong_fail.Integral()/(0.0001+h_wrongU_fail.Integral()))
      h_wrongD_fail.Scale(h_wrong_fail.Integral()/(0.0001+h_wrongD_fail.Integral()))
   else:
      h_wrongU_fail, h_wrongD_fail = apply_closure(h_wrong_fail, d)

   dir1=fout.mkdir(categ)
   dir1.cd()
   h_wrong.SetName("Fake")
   h_wrong.Write()
   h_wrongU.SetName("Fake_shape_"+categ+"Up")
   h_wrongD.SetName("Fake_shape_"+categ+"Down")
   h_wrongU.Write()
   h_wrongD.Write()

   dir2=fout.mkdir(categ+"_fail")
   dir2.cd()
   h_wrong_fail.SetName("Fake")
   h_wrong_fail.Write()
   h_wrongU_fail.SetName("Fake_shape_"+categ+"Up")
   h_wrongD_fail.SetName("Fake_shape_"+categ+"Down")
   h_wrongU_fail.Write()
   h_wrongD_fail.Write()

fout.Close()