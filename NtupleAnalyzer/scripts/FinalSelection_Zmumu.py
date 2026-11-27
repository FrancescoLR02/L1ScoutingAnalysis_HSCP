from ROOT import RDataFrame, TFile, TChain, TTree, TFile, TH1D, TLorentzVector,TCanvas
import numpy as np
import sys
from math import cos,sin,sqrt,pi
import ROOT
import time as timer
time_start=timer.time()
ROOT.gInterpreter.AddIncludePath('/eos/user/f/flarover/HSCP_2025/HSCPanalysis/CMSSW_15_0_10/src/L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/lib')
ROOT.gInterpreter.Declare('#include "basic_sel.h"')
ROOT.gSystem.Load('/eos/user/f/flarover/HSCP_2025/HSCPanalysis/CMSSW_15_0_10/src/L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/lib/basic_sel_cpp.so')

input_file = sys.argv[1]
output_file = sys.argv[2]

sim = True
isdata = not sim

weight=1.0

df = RDataFrame("Events",input_file)

nentries = df.Count().GetValue()

print ("isdata ", isdata)

print ("Before selection total entries", nentries)

mode = 'Skimmed'
kb = f"L1KBMTF{mode}"   # KBMTF collection, used only for track/stub info

def kbvar(var, k):
    # value from the matched KBMTF track, -99 if no match
    return f"{k}<n{kb} ? {kb}_{var}[{k}] : -99"

df = df.Filter("nSkimmedL1Mu>1")

df_var=df.Define("idx1","GetIndex_nostub(1,nSkimmedL1Mu, SkimmedL1Mu_pt, SkimmedL1Mu_eta, SkimmedL1Mu_phi)").Define("idx2","GetIndex_nostub(2,nSkimmedL1Mu, SkimmedL1Mu_pt, SkimmedL1Mu_eta, SkimmedL1Mu_phi)")

df_var=df_var.Define("my_mu1","GetLepVector(idx1,SkimmedL1Mu_pt,SkimmedL1Mu_eta,SkimmedL1Mu_phi)")\
        .Define("my_mu2","GetLepVector(idx2,SkimmedL1Mu_pt,SkimmedL1Mu_eta,SkimmedL1Mu_phi)")\
        .Define("isOS","SkimmedL1Mu_hwCharge[idx1]*SkimmedL1Mu_hwCharge[idx2]<0")

df_var = df_var.Filter("idx1!=idx2 && my_mu1.Pt()>20 && my_mu2.Pt()>20 && fabs(my_mu1.Eta())<0.83 && fabs(my_mu2.Eta())<0.83")

df_var = df_var.Define("mmumu","(my_mu1+my_mu2).M()").Define("DRmumu","my_mu1.DeltaR(my_mu2)")

df = df_var.Filter("mmumu>50 && DRmumu>0.3").Define("xsweight","{}".format(weight))

# match each selected L1 muon to the closest KBMTF track
df = df.Define("kidx1", f"GetMatchedIndex(my_mu1.Eta(), my_mu1.Phi(), n{kb}, {kb}_eta, {kb}_phi, 0.3)")\
       .Define("kidx2", f"GetMatchedIndex(my_mu2.Eta(), my_mu2.Phi(), n{kb}, {kb}_eta, {kb}_phi, 0.3)")

df = df.Define("bxspread1", f"GetBxSpread(n{kb}, kidx1, {kb}_nStub, {kb}_s1Bx, {kb}_s2Bx, {kb}_s3Bx, {kb}_s4Bx)")\
        .Define("bxspread2", f"GetBxSpread(n{kb}, kidx2, {kb}_nStub, {kb}_s1Bx, {kb}_s2Bx, {kb}_s3Bx, {kb}_s4Bx)")\
        .Define("nstub1", f"GetNstub(n{kb}, kidx1, {kb}_nStub)")\
        .Define("nstub2", f"GetNstub(n{kb}, kidx2, {kb}_nStub)")\
        .Define("pt1","my_mu1.Pt()").Define("eta1","my_mu1.Eta()").Define("phi1","my_mu1.Phi()") \
        .Define("charge1","SkimmedL1Mu_hwCharge[idx1]").Define("qual1","SkimmedL1Mu_hwQual[idx1]") \
        .Define("stub1Bx1",kbvar("s1Bx","kidx1")).Define("stub2Bx1",kbvar("s2Bx","kidx1")).Define("stub3Bx1",kbvar("s3Bx","kidx1")).Define("stub4Bx1",kbvar("s4Bx","kidx1")) \
        .Define("stub1Station1",kbvar("s1Station","kidx1")).Define("stub2Station1",kbvar("s2Station","kidx1")).Define("stub3Station1",kbvar("s3Station","kidx1")).Define("stub4Station1",kbvar("s4Station","kidx1")) \
        .Define("stub1Sector1",kbvar("s1Sector","kidx1")).Define("stub2Sector1",kbvar("s2Sector","kidx1")).Define("stub3Sector1",kbvar("s3Sector","kidx1")).Define("stub4Sector1",kbvar("s4Sector","kidx1")) \
        .Define("stub1Wheel1",kbvar("s1Wheel","kidx1")).Define("stub2Wheel1",kbvar("s2Wheel","kidx1")).Define("stub3Wheel1",kbvar("s3Wheel","kidx1")).Define("stub4Wheel1",kbvar("s4Wheel","kidx1")) \
        .Define("stub1Bx2",kbvar("s1Bx","kidx2")).Define("stub2Bx2",kbvar("s2Bx","kidx2")).Define("stub3Bx2",kbvar("s3Bx","kidx2")).Define("stub4Bx2",kbvar("s4Bx","kidx2")) \
        .Define("stub1Station2",kbvar("s1Station","kidx2")).Define("stub2Station2",kbvar("s2Station","kidx2")).Define("stub3Station2",kbvar("s3Station","kidx2")).Define("stub4Station2",kbvar("s4Station","kidx2")) \
        .Define("dxy1","SkimmedL1Mu_hwDXY[idx1]") \
        .Define("pt2","my_mu2.Pt()").Define("eta2","my_mu2.Eta()").Define("phi2","my_mu2.Phi()") \
        .Define("charge2","SkimmedL1Mu_hwCharge[idx2]").Define("qual2","SkimmedL1Mu_hwQual[idx2]") \
        .Define("dxy2","SkimmedL1Mu_hwDXY[idx2]") \
        .Define("hwK1",kbvar("hwK","kidx1")) \
        .Define("hwK2",kbvar("hwK","kidx2")) \
        .Define("ngen","{}".format(nentries))

if (isdata):
    df = df.Define("met",kbvar("met_bx0","kidx1"))
else:
    df = df.Define("met","L1MET_pt[0]")

if isdata:
   df = df.Define("is_colliding", "IsColliding(run,bunchCrossing)")
   df = df.Define("is_earlier_colliding", "IsEarlierColliding(run,bunchCrossing,1,is_colliding)")
   df = df.Define("genbeta1","{}".format(weight)) \
          .Define("genpt1","{}".format(weight)) \
          .Define("genbeta2","{}".format(weight)) \
          .Define("genpt2","{}".format(weight)) \
          .Define("geneta2","{}".format(weight)) \
          .Define("geneta1","{}".format(weight))
else:
   df = df.Define("is_colliding", "true").Define("is_earlier_colliding", "true")
   df = df.Define("genbeta1","Get_genbeta(my_mu1.Eta(), my_mu1.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid, Gen_beta)") \
          .Define("genpt1","Get_genbeta(my_mu1.Eta(), my_mu1.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid, Gen_pt)") \
          .Define("genbeta2","Get_genbeta(my_mu2.Eta(), my_mu2.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid, Gen_beta)") \
          .Define("genpt2","Get_genbeta(my_mu2.Eta(), my_mu2.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid, Gen_pt)") \
          .Define("geneta1","Get_geneta(my_mu1.Eta(), my_mu1.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid)") \
          .Define("geneta2","Get_geneta(my_mu2.Eta(), my_mu2.Phi(), nGen, Gen_eta, Gen_phi, Gen_pdgid)")

columns = ROOT.std.vector("string")()
for c in ("run", "luminosityBlock", "bunchCrossing", "orbitNumber", \
        "mmumu", "isOS", "DRmumu", "xsweight", "met", "is_colliding", "is_earlier_colliding", \
        "bxspread1", "bxspread2", "nstub1", "nstub2",\
        "genbeta1","genpt1","genbeta2","genpt2", \
        "stub1Bx1", "stub2Bx1", "stub3Bx1", "stub4Bx1", "stub1Bx2", "stub2Bx2", "stub3Bx2", "stub4Bx2", \
        "stub1Station1", "stub2Station1", "stub3Station1", "stub4Station1", "stub1Station2", "stub2Station2", "stub3Station2", "stub4Station2", \
        "stub1Sector1", "stub2Sector1", "stub3Sector1", "stub4Sector1", "stub1Wheel1", "stub2Wheel1", "stub3Wheel1", "stub4Wheel1", \
        "pt1","eta1","phi1","charge1","qual1","dxy1","pt2","eta2","phi2","charge2","qual2","dxy2", "hwK1", "hwK2",\
         "geneta1", "geneta2", "ngen"):
    columns.push_back(c)

df.Snapshot("Events",output_file,columns)

nentries = df.Count().GetValue()
print ("After selection entries", nentries)

time_end=timer.time()
print('totally cost',time_end-time_start)