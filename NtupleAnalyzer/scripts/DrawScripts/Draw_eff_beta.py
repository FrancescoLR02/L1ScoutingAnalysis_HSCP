#!/usr/bin/env python3
"""L1 tagging efficiency vs gen beta, split by the BX spread of the matched KBMTF track.

   python3 Draw_eff_beta.py                       # all tau' mass points
   python3 Draw_eff_beta.py --masses 4000         # one mass point
   python3 Draw_eff_beta.py --sample GluinoBall --max-files 50

The efficiency is computed w.r.t. generated HSCPs inside the barrel acceptance, so it
needs the gen collections: the input is the KalmanFilterOut ntuples, NOT the Skimming
ones (those keep only the reco-matched candidates, i.e. the numerator).
"""
import argparse
import glob
import os
import sys

import ROOT

INDIR = "/eos/user/f/flarover/DATA/AnalysisHSCP/reKBMTF/SlowHSCP_Sim/KalmanFilterOut"

# bottom-to-top order of the stack
CATEGORIES = [(3, "#DeltaBX #geq 3", "#964a8b"),
              (2, "#DeltaBX = 2",    "#e42536"),
              (1, "#DeltaBX = 1",    "#f89c20"),
              (0, "#DeltaBX = 0",    "#3f90da")]
HLTCOLOR = "#832db6"

CANVAS = (800, 800)
# ROOT sizes text as a fraction of the pad height: the sizes below are quoted for an
# 800 px tall canvas and rescale with it
TS = 800.0 / CANVAS[1]
SIZE = {"axis_title": 0.045, "axis_label": 0.038, "legend": 0.040,
        "cms": 0.066, "sim": 0.051, "header": 0.040, "sample": 0.042}

ROOT.gROOT.SetBatch(True)

ROOT.gInterpreter.Declare(r'''
#include <ROOT/RVec.hxx>
#include <cmath>
using namespace ROOT::VecOps;

bool isHSCPpid(int p){
   p = std::abs(p);
   return (p==17 || p==16975 || p==1000015 || (p>=1000993 && p<=1093334));
}

float dphi_(float a, float b){
   float d = a-b;
   while (d >  M_PI) d -= 2*M_PI;
   while (d < -M_PI) d += 2*M_PI;
   return d;
}

float dR_(float e1, float p1, float e2, float p2){
   float de = e1-e2, dp = dphi_(p1,p2);
   return std::sqrt(de*de + dp*dp);
}

// BX spread of every KBMTF candidate: max(stub BX) - min(stub BX) over its stubs.
// Same quantity as the digits of GetBxSpread() in lib/basic_sel.h, collapsed to its span.
RVec<int> BxSpanAll(const RVec<Short_t> &nstub, const RVec<Short_t> &bx1, const RVec<Short_t> &bx2,
                    const RVec<Short_t> &bx3,   const RVec<Short_t> &bx4){
   RVec<int> out; out.reserve(nstub.size());
   for (size_t i=0; i<nstub.size(); ++i){
      int mn = bx1[i], mx = bx1[i];
      mn = std::min(mn,(int)bx2[i]); mx = std::max(mx,(int)bx2[i]);
      if (nstub[i]>2){ mn = std::min(mn,(int)bx3[i]); mx = std::max(mx,(int)bx3[i]); }
      if (nstub[i]>3){ mn = std::min(mn,(int)bx4[i]); mx = std::max(mx,(int)bx4[i]); }
      out.push_back(mx-mn);
   }
   return out;
}

// For each gen HSCP: BX spread of the closest KBMTF candidate within dRmax, -1 if none.
RVec<int> MatchSpan(const RVec<float> &geneta, const RVec<float> &genphi,
                    const RVec<float> &treta,  const RVec<float> &trphi,
                    const RVec<int> &span, float dRmax){
   RVec<int> out; out.reserve(geneta.size());
   for (size_t g=0; g<geneta.size(); ++g){
      int best = -1; float bestdr = dRmax;
      for (size_t t=0; t<treta.size(); ++t){
         float d = dR_(geneta[g],genphi[g],treta[t],trphi[t]);
         if (d < bestdr){ bestdr = d; best = span[t]; }
      }
      out.push_back(best);
   }
   return out;
}

// For each gen HSCP: 1 if an HLT trigger object sits within dRmax, 0 otherwise.
RVec<int> MatchHLT(const RVec<float> &geneta, const RVec<float> &genphi,
                   const RVec<float> &objeta, const RVec<float> &objphi, float dRmax){
   RVec<int> out; out.reserve(geneta.size());
   for (size_t g=0; g<geneta.size(); ++g){
      int matched = 0;
      for (size_t t=0; t<objeta.size(); ++t)
         if (dR_(geneta[g],genphi[g],objeta[t],objphi[t]) < dRmax) matched = 1;
      out.push_back(matched);
   }
   return out;
}
''')


def book(files, args):
   """Return (denominator, {category: numerator}, hlt numerator) as lazy RDF histograms."""
   df = ROOT.RDataFrame("Events", files)
   df = (df.Define("gmask", "Map(Gen_pdgid, isHSCPpid) && abs(Gen_eta) < {}".format(args.eta_cut))
           .Define("gbeta", "Gen_beta[gmask]")
           .Define("geta",  "Gen_eta[gmask]")
           .Define("gphi",  "Gen_phi[gmask]")
           .Define("span",  "BxSpanAll(L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx,"
                            "          L1KBMTFSkimmed_s3Bx,  L1KBMTFSkimmed_s4Bx)")
           .Define("gspan", "MatchSpan(geta, gphi, L1KBMTFSkimmed_eta, L1KBMTFSkimmed_phi, span, {}f)".format(args.dr))
           .Define("ghlt",  "MatchHLT(geta, gphi, TriggerObjects_eta, TriggerObjects_phi, {}f)".format(args.dr)))

   binning = (args.nbins, 0.0, 1.0)
   den = df.Histo1D(("den", ";#beta;Efficiency") + binning, "gbeta")

   num = {}
   for cat, _, _ in CATEGORIES:
      cut = "gspan >= 3" if cat == 3 else "gspan == {}".format(cat)
      num[cat] = (df.Define("beta_cat{}".format(cat), "gbeta[{}]".format(cut))
                    .Histo1D(("num{}".format(cat), "") + binning, "beta_cat{}".format(cat)))

   hlt = (df.Define("beta_hlt", "gbeta[ghlt == 1]")
            .Histo1D(("hlt", "") + binning, "beta_hlt"))
   return den, num, hlt


def beta_endpoint(hden):
   """Upper beta edge of the last bin holding generated HSCPs.

   The reach in beta shrinks as the mass grows (0.80 at 4 TeV, 0.40 at 6 TeV), so the
   excluded region has to follow the sample rather than sit at a fixed value.
   """
   last = 0.0
   for i in range(1, hden.GetNbinsX() + 1):
      if hden.GetBinContent(i) > 0:
         last = hden.GetXaxis().GetBinUpEdge(i)
   return last if last > 0.0 else 1.0


def efficiency(hnum, hden, name, veto, blank):
   """num/den with binomial errors, blanked above the beta veto."""
   h = hnum.Clone(name)
   h.SetDirectory(0)
   ROOT.SetOwnership(h, False)
   h.Divide(hnum, hden, 1.0, 1.0, "B")
   if blank:
      for i in range(1, h.GetNbinsX() + 1):
         if h.GetXaxis().GetBinLowEdge(i) >= veto - 1e-9:
            h.SetBinContent(i, 0.0)
            h.SetBinError(i, 0.0)
   return h


def draw(mass, den, num, hlt, veto, args):
   ROOT.gStyle.SetOptStat(0)
   c = ROOT.TCanvas("c_{:g}".format(mass), "", *CANVAS)
   c.SetTicks(1, 1)
   c.SetLeftMargin(0.13)
   c.SetRightMargin(0.04)
   c.SetTopMargin(0.075)
   c.SetBottomMargin(0.10)

   stack = ROOT.THStack("stack_{:g}".format(mass), "")
   ROOT.SetOwnership(stack, False)
   keep = [c, stack]
   eff = {}
   for cat, label, color in CATEGORIES:
      h = efficiency(num[cat], den, "eff_spread{}_{:g}".format(cat, mass),
                     veto, args.blank_above_veto)
      h.SetFillColor(ROOT.TColor.GetColor(color))
      h.SetLineColor(ROOT.kBlack)
      h.SetLineWidth(1)
      h.SetTitle(label)
      stack.Add(h, "hist")
      eff[cat] = h
      keep.append(h)

   # the stack has to be the first thing drawn: in ROOT 6.32 painting it over an
   # already drawn axis frame segfaults inside THStack::BuildAndPaint
   stack.Draw("hist")
   stack.SetMinimum(0.0)
   stack.SetMaximum(1.4)
   for axis, title in ((stack.GetXaxis(), "#beta"), (stack.GetYaxis(), "Efficiency")):
      axis.SetTitle(title)
      axis.SetTitleSize(SIZE["axis_title"] * TS)
      axis.SetLabelSize(SIZE["axis_label"] * TS)
   stack.GetXaxis().SetTitleOffset(1.05)
   stack.GetYaxis().SetTitleOffset(1.30)

   h_hlt = efficiency(hlt, den, "eff_hlt_{:g}".format(mass), veto, args.blank_above_veto)
   h_hlt.SetLineColor(ROOT.TColor.GetColor(HLTCOLOR))
   h_hlt.SetLineStyle(2)
   h_hlt.SetLineWidth(2)
   h_hlt.SetFillStyle(0)
   h_hlt.Draw("hist same")
   keep.append(h_hlt)

   # beta region beyond the reach of this mass point, hatched
   if veto < 1.0:
      box = ROOT.TBox(veto, 0.0, 1.0, 1.0)
      box.SetFillColorAlpha(ROOT.kGray + 1, 0.35)
      box.SetFillStyle(3345)
      box.SetLineColor(ROOT.kBlack)
      box.Draw("l")
      keep.append(box)

   ROOT.gPad.RedrawAxis()

   leg = ROOT.TLegend(0.16, 0.775, 0.96, 0.905)
   leg.SetNColumns(3)
   leg.SetBorderSize(0)
   leg.SetFillStyle(0)
   leg.SetTextSize(SIZE["legend"] * TS)
   for cat, label, _ in reversed(CATEGORIES):          # legend order = stack order, top first
      leg.AddEntry(eff[cat], label, "f")
   leg.AddEntry(h_hlt, "HLT match", "l")
   leg.Draw()
   keep.append(leg)

   # header holds only "CMS Simulation" and the energy: at these sizes the mass string
   # no longer fits between them, so it goes inside the frame, under the legend
   tex = ROOT.TLatex()
   tex.SetNDC()
   tex.SetTextAlign(11)
   tex.SetTextFont(61)
   tex.SetTextSize(SIZE["cms"] * TS)
   tex.DrawLatex(0.13, 0.940, "CMS")
   tex.SetTextFont(52)
   tex.SetTextSize(SIZE["sim"] * TS)
   tex.DrawLatex(0.265, 0.940, "Private work")
   tex.SetTextAlign(31)
   tex.SetTextFont(42)
   tex.SetTextSize(SIZE["header"] * TS)
   tex.DrawLatex(0.96, 0.940, "13.6 TeV")
   tex.SetTextAlign(11)
   tex.SetTextSize(SIZE["sample"] * TS)
   tex.DrawLatex(0.18, 0.715, "m(HSCP) = {:g} GeV".format(mass))

   base = os.path.join(args.outdir, "eff_beta_{}_{:g}".format(args.sample, mass))
   c.SaveAs(base + ".png")
   c.SaveAs(base + ".pdf")
   return keep


def main():
   p = argparse.ArgumentParser(description=__doc__,
                               formatter_class=argparse.RawDescriptionHelpFormatter)
   p.add_argument("--indir", default=INDIR, help="folder holding one subfolder per mass point")
   p.add_argument("--sample", default="HSCPtauPrime", help="sample prefix of those subfolders")
   p.add_argument("--masses", type=float, nargs="+", default=None, help="mass points (default: all found)")
   p.add_argument("--max-files", type=int, default=300, help="files per mass point, 0 = all")
   p.add_argument("--outdir", default=".", help="where the plots go")
   p.add_argument("--nbins", type=int, default=20, help="beta bins between 0 and 1")
   p.add_argument("--eta-cut", type=float, default=0.83, help="barrel acceptance on the gen HSCP")
   p.add_argument("--dr", type=float, default=0.3, help="gen-to-track and gen-to-HLT matching cone")
   p.add_argument("--beta-veto", default="auto",
                  help="upper beta edge of the hatched region: a number, or 'auto' (default) "
                       "to take the end of the generated spectrum of each mass point")
   p.add_argument("--keep-above-veto", dest="blank_above_veto", action="store_false",
                  help="also draw the bins inside the hatched region")
   p.add_argument("--threads", type=int, default=8, help="implicit MT threads, 0 = off")
   args = p.parse_args()
   fixed_veto = None if args.beta_veto == "auto" else float(args.beta_veto)

   if args.threads > 0:
      ROOT.EnableImplicitMT(args.threads)

   folders = sorted(glob.glob(os.path.join(args.indir, args.sample + "_*")),
                    key=lambda f: float(f.rsplit("_", 1)[1]))
   if not folders:
      sys.exit("no '{}_*' folders under {}".format(args.sample, args.indir))
   if args.masses:
      wanted = set(args.masses)
      folders = [f for f in folders if float(f.rsplit("_", 1)[1]) in wanted]
      if not folders:
         sys.exit("none of the requested mass points exist under {}".format(args.indir))

   if args.outdir and not os.path.isdir(args.outdir):
      os.makedirs(args.outdir)
   fout = ROOT.TFile(os.path.join(args.outdir, "eff_beta_{}.root".format(args.sample)), "RECREATE")

   for folder in folders:
      mass = float(folder.rsplit("_", 1)[1])
      files = sorted(glob.glob(os.path.join(folder, "*.root")))
      if args.max_files > 0:
         files = files[:args.max_files]
      if not files:
         print("  no root files in {}, skipped".format(folder))
         continue
      print("m = {:g} GeV: {} files".format(mass, len(files)))

      den, num, hlt = book(files, args)
      den = den.GetValue()
      num = {cat: h.GetValue() for cat, h in num.items()}
      hlt = hlt.GetValue()

      ngen = den.GetEntries()
      nrec = sum(h.GetEntries() for h in num.values())
      if ngen == 0:
         print("  no gen HSCP in acceptance, skipped")
         continue
      print("  gen in acceptance {:.0f}, tagged {:.0f} ({:.3f}), HLT matched {:.0f} ({:.3f}),"
            " beta reach {:.2f}".format(ngen, nrec, nrec / ngen,
                                        hlt.GetEntries(), hlt.GetEntries() / ngen, beta_endpoint(den)))

      veto = fixed_veto if fixed_veto is not None else beta_endpoint(den)
      keep = draw(mass, den, num, hlt, veto, args)

      fout.cd()
      den.Write("den_{:g}".format(mass))
      for cat in num:
         num[cat].Write("num_spread{}_{:g}".format(cat, mass))
      hlt.Write("num_hlt_{:g}".format(mass))
      for h in keep:
         if isinstance(h, ROOT.TH1) and h.GetName().startswith("eff"):
            h.Write()

   fout.Close()
   print("plots and histograms written to {}".format(os.path.abspath(args.outdir)))


if __name__ == "__main__":
   main()
