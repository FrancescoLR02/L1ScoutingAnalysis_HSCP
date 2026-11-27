#include <iostream>
#include <string>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "Correction_tr_Tree.h"
#include "KCorrection.h"   // kcorr::sectorBin, kcorr::etaBin

using namespace std;

//!  g++ -O3 ObservablesHistograms.cc -o ObservablesHistograms.exe $(root-config --cflags --glibs)
//!  ./ObservablesHistograms.exe input.root output.root <modKBMTF|reKBMTF|imprKBMTF>

// Delta(S,W,nS) applied inside the KF for imprKBMTF
const double DELTA_PHI[12] = {
    -4.121600895927393,  15.268176696901339,  16.787513577493744,
     4.406041792725551,  -8.46837104099353,  -3.180584293957883,
     6.320765159884926,  16.940575782840046,  14.18659262902967,
     0.4998920018405677, -13.971459858714335, -17.433843353574677
};
const double DELTA_ETA[5] = {
   -5.214493750819151, -1.7104149649665852, 0.8090226883473493,
    2.7723186296461275,  3.649231297455045
};
const double DELTA_NSTUB[3] = { -0.527, 0.287, -0.342 };   // nstub = 2, 3, 4

bool passQuality(int nstub, int qual, int K){
   if(fabs(K) > 550) return false;
   if (nstub == 2) return qual > 12;
   if (nstub == 3) return qual > 13;
   if (nstub == 4) return qual > 14;
   return false;
}

// same as Get_newpt, but with a non-integer K
double Get_newpt(double oldK){
   double K = oldK - 9;
   if (K == 0) K = 1;
   double lsb = 1.25 / double(1 << 13);
   double FK = fabs(K);

   if (FK > 2047) FK = 2047.;

   FK = FK * lsb;

   //step 1 -material and B-field
   FK = .8569 * FK / (1.0 + 0.1144 * FK);

   double pt = 0;
   if (FK != 0) pt = 2.0 / FK;

   if (pt > 2000) pt = 2000;
   if (pt < 8)    pt = 8;

   return pt/2;
}

int main(int argc, char** argv) {

   std::string name = argv[3];
   bool isMod  = (name == "modKBMTF");
   bool isImpr = (name == "imprKBMTF");
   if (!isMod && !isImpr && name != "reKBMTF") { cerr << "name must be modKBMTF, reKBMTF or imprKBMTF" << endl; return 1; }

   TFile *fin = TFile::Open(argv[1], "READ");
   TTree *arbre = (TTree*) fin->Get("Events");

   const char* kname = arbre->GetBranch("hwK1") ? "hwK1" : "HwK1";

   // read only the branches we need
   arbre->SetBranchStatus("*", 0);
   const char* used[6] = {kname, "pt1", "dxy1", "nstub1", "qual1", "charge1"};
   for (auto b : used) arbre->SetBranchStatus(b, 1);
   if (isImpr) { arbre->SetBranchStatus("phi1", 1); arbre->SetBranchStatus("eta1", 1); }

   ScalarBranch b_K, b_pt, b_dxy, b_nstub, b_qual, b_charge, b_phi, b_eta;
   b_K.connect(arbre, kname);
   b_pt.connect(arbre, "pt1");
   b_dxy.connect(arbre, "dxy1");
   b_nstub.connect(arbre, "nstub1");
   b_qual.connect(arbre, "qual1");
   b_charge.connect(arbre, "charge1");
   if (isImpr) { b_phi.connect(arbre, "phi1"); b_eta.connect(arbre, "eta1"); }

   TH1::AddDirectory(kFALSE);
   TH1D* h_K   = new TH1D("h_K",   "signed hwK [LSB]", 1400, -700, 700);
   TH1D* h_pt  = new TH1D("h_pt",  "L1 p_{T} [GeV]",   150, 0, 1100);
   TH1D* h_dxy = (isMod || isImpr) ? new TH1D("h_dxy", "d_{xy}", 80, 0, 4)
                                   : new TH1D("h_dxy", "d_{xy}",  4, 0, 4);
   TH1D* h_charge = new TH1D("h_charge", "h_charge", 3, -1, 2);
   TH1D* h_pt_m  = new TH1D("h_pt_m",  "h_pt_m",   150, 0, 1050);
   TH1D* h_pt_p  = new TH1D("h_pt_p",  "h_pt_p",   150, 0, 1050);
   TH1D* h_flip  = new TH1D("h_flip_pt", "sign changed by #Delta;L1 p_{T} [GeV]", 150, 0, 1050);

   long nTot = 0, nFlip = 0, nBad = 0;

   Long64_t nentries = arbre->GetEntries();
   for (Long64_t ev = 0; ev < nentries; ++ev) {
      arbre->GetEntry(ev);
      if (ev % 2000000 == 0) { fprintf(stdout, "\r  Processed events: %8lld of %8lld ", ev, nentries); fflush(stdout); }

      double K = double(b_K);
      int nstub = int(b_nstub);
      if (!passQuality(nstub, int(b_qual), int(K))) continue;

      // modKBMTF: Get_newpt, reKBMTF and imprKBMTF: pt1
      double pt = isMod ? Get_newpt(K) : double(b_pt);

      // charge: charge1 for modKBMTF and reKBMTF, sign of the corrected K for imprKBMTF
      double charge = double(b_charge);
      bool   isPos  = (int(b_charge) > 0);

      if (isImpr) {
         // undo Delta to get the K before the correction (assumes the KF did K - Delta)
         int    sec   = kcorr::sectorBin(double(b_phi));
         int    w     = kcorr::etaBin(double(b_eta));
         double delta = DELTA_PHI[sec] + DELTA_ETA[w] + DELTA_NSTUB[nstub - 2];
         double Kraw  = K + delta;

         bool posK = (K >= 0);                                          // charge of the corrected track
         if ((Kraw >= 0) != posK) { ++nFlip; h_flip->Fill(pt); }        // Delta changed the sign
         if (posK != isPos) ++nBad;                                     // charge1 disagrees with K
         ++nTot;

         isPos  = posK;                // fix: charge from the corrected K
         charge = posK ? +1 : -1;
      }

      h_pt->Fill(pt);
      h_charge->Fill(charge);
      if (isPos) h_pt_p->Fill(pt);
      else       h_pt_m->Fill(pt);
      h_dxy->Fill(double(b_dxy));
      //if (fabs(K) <= 9) continue;
      h_K->Fill(K);
   }

   if (isImpr)
      printf("\n  tracks: %ld   flipped by Delta: %ld   charge1 != sign(K): %ld\n", nTot, nFlip, nBad);

   TFile *fout = TFile::Open(argv[2], "RECREATE");
   fout->mkdir(name.c_str())->cd();
   h_K->Write();
   h_pt->Write();
   h_pt_m->Write();
   h_pt_p->Write();
   h_charge->Write();
   h_dxy->Write();
   if (isImpr) h_flip->Write();
   fout->Close();

   return 0;
}