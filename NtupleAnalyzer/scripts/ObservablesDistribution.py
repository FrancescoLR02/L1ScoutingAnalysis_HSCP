from ROOT import RDataFrame, TFile
import sys
import ROOT
import time as timer

time_start = timer.time()

ROOT.gInterpreter.AddIncludePath('/eos/user/f/flarover/HSCP_2025/HSCPanalysis/CMSSW_15_0_10/src/L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/lib')
ROOT.gInterpreter.Declare('#include "basic_sel.h"')
ROOT.gSystem.Load('/eos/user/f/flarover/HSCP_2025/HSCPanalysis/CMSSW_15_0_10/src/L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/lib/basic_sel_cpp.so')

# Declare the histogram helper functions operating on RVecs
ROOT.gInterpreter.Declare("""
#include <ROOT/RVec.hxx>
#include <cmath>

using namespace ROOT::VecOps;

bool passSelection_single(int qual, int nstub) {
   if (qual < 12)               return false;
   if (nstub == 4 && qual < 14) return false;
   if (nstub == 3 && qual < 13) return false;
   return true;
}

RVec<int> get_L1K_vec(const RVec<Short_t>& oldK, const RVec<Short_t>& qual, const RVec<Short_t>& nstub) {
   RVec<int> out;
   for (size_t i = 0; i < oldK.size(); ++i) {
      if (!passSelection_single(qual[i], nstub[i])) continue;
      float K = oldK[i] - 9;
      if (K == 0) K = 1;
      float FK = std::abs(K);
      int charge = K / FK;
      if (FK > 2047) FK = 2047.;
      if (FK < 28)   FK = 28.;
      out.push_back(FK * charge);
   }
   return out;
}

RVec<int> get_modK_vec(const RVec<Short_t>& oldK, const RVec<Short_t>& qual, const RVec<Short_t>& nstub) {
   RVec<int> out;
   for (size_t i = 0; i < oldK.size(); ++i) {
      if (!passSelection_single(qual[i], nstub[i])) continue;
      float K = oldK[i] - 9;
      if (K == 0) K = 1;
      float FK = std::abs(K);
      int charge = K / FK;
      if (FK > 2047) FK = 2047.;
      if (FK < 9)    FK = 9.;
      out.push_back(FK * charge);
   }
   return out;
}

RVec<float> get_modpT_vec(const RVec<Short_t>& oldK, const RVec<Short_t>& qual, const RVec<Short_t>& nstub) {
   RVec<float> out;
   for (size_t i = 0; i < oldK.size(); ++i) {
      if (!passSelection_single(qual[i], nstub[i])) continue;
      out.push_back(Get_newpt(oldK[i])); // Uses Get_newpt from basic_sel.h
   }
   return out;
}
""")

input_file  = sys.argv[1]
output_file = sys.argv[2]
histo_file  = sys.argv[3] if len(sys.argv) > 3 else "histos_" + output_file

df = RDataFrame("Events", input_file)
print("Before selection total entries:", df.Count().GetValue())

# 1. Event skimming
df = df.Filter("nL1KBMTFSkimmed>0")

df = df.Define("idx1", "GetIndex(1, nL1KBMTFSkimmed, L1KBMTFSkimmed_pt, L1KBMTFSkimmed_eta, L1KBMTFSkimmed_phi, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx, L1KBMTFSkimmed_hwK)") \
       .Define("idx2", "GetIndex(2, nL1KBMTFSkimmed, L1KBMTFSkimmed_pt, L1KBMTFSkimmed_eta, L1KBMTFSkimmed_phi, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx, L1KBMTFSkimmed_hwK)")

df = df.Define("nstub1", "L1KBMTFSkimmed_nStub[idx1]").Define("nstub2", "L1KBMTFSkimmed_nStub[idx2]")

df = df.Define("bxspread1", "GetBxSpread(nL1KBMTFSkimmed, idx1, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx)") \
       .Define("bxspread2", "GetBxSpread(nL1KBMTFSkimmed, idx2, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx)") \
       .Define("isL1MuMatched1", "IsL1MuMatched(nL1KBMTFSkimmed, idx1,L1KBMTFSkimmed_pt,L1KBMTFSkimmed_eta,L1KBMTFSkimmed_phi,nSkimmedL1Mu,SkimmedL1Mu_pt,SkimmedL1Mu_eta,SkimmedL1Mu_phi)") \
       .Define("isL1MuMatched2", "IsL1MuMatched(nL1KBMTFSkimmed, idx2,L1KBMTFSkimmed_pt,L1KBMTFSkimmed_eta,L1KBMTFSkimmed_phi,nSkimmedL1Mu,SkimmedL1Mu_pt,SkimmedL1Mu_eta,SkimmedL1Mu_phi)") \
       .Define("stationspread1", "GetStationSpread(nL1KBMTFSkimmed, idx1, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Station, L1KBMTFSkimmed_s2Station, L1KBMTFSkimmed_s3Station, L1KBMTFSkimmed_s4Station)") \
       .Define("stationspread2", "GetStationSpread(nL1KBMTFSkimmed, idx2, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Station, L1KBMTFSkimmed_s2Station, L1KBMTFSkimmed_s3Station, L1KBMTFSkimmed_s4Station)") \
       .Define("firstbx1", "GetFirstBx(nL1KBMTFSkimmed, idx1, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx)") \
       .Define("firstbx2", "GetFirstBx(nL1KBMTFSkimmed, idx2, L1KBMTFSkimmed_nStub, L1KBMTFSkimmed_s1Bx, L1KBMTFSkimmed_s2Bx, L1KBMTFSkimmed_s3Bx, L1KBMTFSkimmed_s4Bx)") \
       .Define("pt1", "Get_newpt(L1KBMTFSkimmed_hwK[idx1])").Define("pt2", "Get_newpt(L1KBMTFSkimmed_hwK[idx2])") \
       .Define("hwK1", "L1KBMTFSkimmed_hwK[idx1]").Define("hwK2", "L1KBMTFSkimmed_hwK[idx2]") \
       .Define("eta1", "L1KBMTFSkimmed_eta[idx1]").Define("eta2", "L1KBMTFSkimmed_eta[idx2]") \
       .Define("phi1", "L1KBMTFSkimmed_phi[idx1]").Define("phi2", "L1KBMTFSkimmed_phi[idx2]") \
       .Define("dxy1", "L1KBMTFSkimmed_hwDXY[idx1]").Define("dxy2", "L1KBMTFSkimmed_hwDXY[idx2]") \
       .Define("qual1", "L1KBMTFSkimmed_hwQual[idx1]").Define("qual2", "L1KBMTFSkimmed_hwQual[idx2]") \
       .Define("charge1", "L1KBMTFSkimmed_hwCharge[idx1]").Define("charge2", "L1KBMTFSkimmed_hwCharge[idx2]") \
       .Define("met_bx0", "GetMET(0,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])") \
       .Define("met_bxm1", "GetMET(1,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])") \
       .Define("met_bxm2", "GetMET(2,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])") \
       .Define("met_bxm3", "GetMET(3,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])") \
       .Define("met_bxm4", "GetMET(4,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])") \
       .Define("met_bxm5", "GetMET(5,firstbx1,L1KBMTFSkimmed_bx[idx1],L1KBMTFSkimmed_met_bx0[idx1],L1KBMTFSkimmed_met_bxm1[idx1],L1KBMTFSkimmed_met_bxm2[idx1],L1KBMTFSkimmed_met_bxm3[idx1],L1KBMTFSkimmed_met_bxm4[idx1],L1KBMTFSkimmed_met_bxm5[idx1],L1KBMTFSkimmed_met_bxm6[idx1],L1KBMTFSkimmed_met_bxm7[idx1],L1KBMTFSkimmed_met_bxm8[idx1],L1KBMTFSkimmed_met_bxm9[idx1])")

#df = df.Filter("(bxspread1>0 || bxspread2>0)")

df = df.Define("is_colliding", "IsColliding(run,firstbx1)") \
       .Define("is_earlier_colliding", "IsEarlierColliding(run,firstbx1,4,is_colliding)")

# 2. Define columns for histogramming on the filtered events
df = df.Define("sel_L1K",   "get_L1K_vec(L1KBMTFSkimmed_hwK, L1KBMTFSkimmed_hwQual, L1KBMTFSkimmed_nStub)") \
       .Define("sel_modK",  "get_modK_vec(L1KBMTFSkimmed_hwK, L1KBMTFSkimmed_hwQual, L1KBMTFSkimmed_nStub)") \
       .Define("sel_modpT", "get_modpT_vec(L1KBMTFSkimmed_hwK, L1KBMTFSkimmed_hwQual, L1KBMTFSkimmed_nStub)")

# 3. Book histograms (lazy action - runs during Snapshot)
h_bx    = df.Histo1D(("BunchCrossing", "BunchCrossing", 3564, -0.5, 3563.5), "bunchCrossing")
h_L1pT  = df.Histo1D(("h_L1pT",  "h_L1pT",  150, 0, 1050),   "SkimmedL1Mu_pt")
h_modpT = df.Histo1D(("h_modpT", "h_modpT", 150, 0, 1050),   "sel_modpT")
h_L1K   = df.Histo1D(("h_L1K",   "h_L1K",   200, -500, 500), "sel_L1K")
h_modK  = df.Histo1D(("h_modK",  "h_modK",  200, -500, 500), "sel_modK")

# 4. Save Skimmed Tree
columns = ROOT.std.vector("string")()
# for c in ("run", "luminosityBlock", "bunchCrossing", "orbitNumber", "is_colliding", "is_earlier_colliding",
#           "idx1", "idx2", "bxspread1", "bxspread2", "stationspread1", "stationspread2",
#           "nstub1", "nstub2", "isL1MuMatched1", "isL1MuMatched2",
#           "firstbx1", "firstbx2", "pt1", "pt2", "eta1", "eta2", "phi1", "phi2",
#           "dxy1", "dxy2", "qual1", "qual2", "charge1", "charge2",
#           "met_bx0", "met_bxm1", "met_bxm2", "met_bxm3", "met_bxm4", "met_bxm5", "hwK1", "hwK2"):
#     columns.push_back(c)

# 4. Save Skimmed Tree (creates output_file and writes the Events tree)
df.Snapshot("Events", output_file, columns)

# 5. Append Histograms to the SAME output_file
fout = TFile.Open(output_file, "UPDATE")
h_bx.Write()
h_L1pT.Write()
h_modpT.Write()
h_L1K.Write()
h_modK.Write()
fout.Close()