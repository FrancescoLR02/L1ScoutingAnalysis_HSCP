#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"

//! g++ -O3 FillingSchemeFiller.cc -o FillingSchemeFiller.exe $(root-config --cflags --glibs)
//! ./FillingSchemeFiller.exe input.root output.root

int main(int argc, char** argv) {

   if (argc < 3) {
      std::cerr << "Usage: " << argv[0] << " input.root output.root" << std::endl;
      return 1;
   }
   std::string input  = argv[1];
   std::string output = argv[2];

   TFile *fin = TFile::Open(input.c_str(), "READ");
   if (!fin || fin->IsZombie()) {
      std::cerr << "Cannot open " << input << std::endl;
      return 1;
   }
   TTree *arbre1 = (TTree*) fin->Get("Events");
   if (!arbre1) {
      std::cerr << "No tree 'Events' in " << input << std::endl;
      return 1;
   }

   // read ONLY the branch used below
   UInt_t bunchCrossing = 0;
   arbre1->SetBranchStatus("*", 0);
   arbre1->SetBranchStatus("bunchCrossing", 1);
   if (arbre1->SetBranchAddress("bunchCrossing", &bunchCrossing) < 0) {
      std::cerr << "Cannot set address for branch bunchCrossing (check its type)" << std::endl;
      return 1;
   }

   TH1D* BunchCrossing = new TH1D("BunchCrossing", "BunchCrossing", 3564, -0.5, 3563.5);

   Long64_t nentries = arbre1->GetEntries();
   for (Long64_t ev = 0; ev < nentries; ++ev) {
      arbre1->GetEntry(ev);
      if (ev % 100000 == 0) {
         fprintf(stdout, "\r  Processed events: %8lld of %8lld ", ev, nentries);
         fflush(stdout);
      }
      BunchCrossing->Fill(bunchCrossing);
   }
   printf("\n  processed events: %lld\n", nentries);

   TFile *fout = TFile::Open(output.c_str(), "RECREATE");
   BunchCrossing->Write();
   fout->Close();
   fin->Close();
   return 0;
}