#!/usr/bin/env python3
"""HLT matching efficiency vs gen beta, tau' and gluino on the same plot.

   python3 Draw_hlt_beta.py

Input: the KalmanFilterOut ntuples (they keep the gen collections), one mass point per sample.
"""
import numpy as np
import matplotlib.pyplot as plt
import mplhep as hep
from hist.intervals import ratio_uncertainty
import ROOT

# ---- set these -------------------------------------------------------------------------
SAMPLES = [  # (legend label, files) -- wildcards are fine
   (r"Nonres. $\tau'$ pair", "/eos/user/f/flarover/DATA/AnalysisHSCP/reKBMTF/SlowHSCP_Sim/HSCP_TauPrime_3000.root"),
   ("Gluino R-hadrons",      "/eos/user/f/flarover/DATA/AnalysisHSCP/reKBMTF/SlowHSCP_Sim/GluinoBall_1000.root"),
]
MASS_LABEL = ""   # e.g. "m = 3 TeV", "" to hide
OUTNAME = "/eos/user/f/flarover/Plots/HLTeff_beta"
# ----------------------------------------------------------------------------------------

ETA_CUT = 0.83   # barrel acceptance on the gen HSCP
DR = 0.3         # gen-to-HLT-object matching cone
NBINS = 20

ROOT.gROOT.SetBatch(True)
ROOT.EnableImplicitMT(8)

ROOT.gInterpreter.Declare(r'''
#include <ROOT/RVec.hxx>
#include <cmath>
using namespace ROOT::VecOps;

bool isHSCPpid(int p){
   p = std::abs(p);
   return (p==17 || p==16975 || p==17953);   // 16975 = stau, 17953 = gluinoball (pdgId stored as int16)
}

float dR_(float e1, float p1, float e2, float p2){
   float de = e1-e2, dp = p1-p2;
   while (dp >  M_PI) dp -= 2*M_PI;
   while (dp < -M_PI) dp += 2*M_PI;
   return std::sqrt(de*de + dp*dp);
}

// For each gen HSCP: 1 if an HLT trigger object sits within dRmax, 0 otherwise.
RVec<int> MatchHLT(const RVec<float> &geneta, const RVec<float> &genphi,
                   const RVec<float> &objeta, const RVec<float> &objphi, float dRmax){
   RVec<int> out(geneta.size(), 0);
   for (size_t g=0; g<geneta.size(); ++g)
      for (size_t t=0; t<objeta.size(); ++t)
         if (dR_(geneta[g],genphi[g],objeta[t],objphi[t]) < dRmax) out[g] = 1;
   return out;
}
''')


def to_numpy(h):
   return np.array([h.GetBinContent(i) for i in range(1, h.GetNbinsX() + 1)])


def hlt_efficiency(i, files):
   df = ROOT.RDataFrame("Events", files)
   df = (df.Define("gmask", "Map(Gen_pdgid, isHSCPpid) && abs(Gen_eta) < {}".format(ETA_CUT))
           .Define("gbeta", "Gen_beta[gmask]")
           .Define("ghlt",  "MatchHLT(Gen_eta[gmask], Gen_phi[gmask], "
                            "TriggerObjects_eta, TriggerObjects_phi, {}f)".format(DR))
           .Define("gbeta_hlt", "gbeta[ghlt == 1]"))
   den = to_numpy(df.Histo1D(("den{}".format(i), "", NBINS, 0.0, 1.0), "gbeta").GetValue())
   num = to_numpy(df.Histo1D(("num{}".format(i), "", NBINS, 0.0, 1.0), "gbeta_hlt").GetValue())
   print("  gen in acceptance {:.0f}, HLT matched {:.0f} ({:.3f})".format(
         den.sum(), num.sum(), num.sum() / max(den.sum(), 1)))

   ok = den > 0   # skip beta bins beyond the reach of the mass point
   eff = num[ok] / den[ok]
   err = ratio_uncertainty(num[ok], den[ok], uncertainty_type="efficiency")   # Clopper-Pearson
   return ok, eff, err


edges = np.linspace(0.0, 1.0, NBINS + 1)
centers = 0.5 * (edges[1:] + edges[:-1])

hep.style.use("CMS")
fig, ax = plt.subplots(figsize=(8, 8))

for i, (label, files) in enumerate(SAMPLES):
   print(label)
   ok, eff, err = hlt_efficiency(i, files)
   ax.errorbar(centers[ok], eff, yerr=err, marker="o", ms=8, lw=2.5, ls="none", label=label)
ax.set_xlabel(r"$\beta^{gen}$")
ax.set_ylabel("HLT matching efficiency")
ax.set_xlim(0.0, 1.0)
ax.set_ylim(0.0, 1.1)
ax.grid(True, alpha=0.5)
ax.legend(fontsize=20, loc="upper left")
hep.cms.label(llabel="Simulation", rlabel=r"13.6 TeV", ax=ax)
if MASS_LABEL:
   ax.text(0.95, 0.94, MASS_LABEL, transform=ax.transAxes, ha="right", va="top", fontsize=24)

plt.tight_layout()
plt.savefig(OUTNAME + ".pdf", bbox_inches="tight")
plt.savefig(OUTNAME + ".png", bbox_inches="tight")