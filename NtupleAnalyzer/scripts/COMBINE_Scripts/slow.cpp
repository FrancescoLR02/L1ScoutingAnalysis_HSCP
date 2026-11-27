#include <string>
#include <map>
#include <set>
#include <iostream>
#include <utility>
#include <vector>
#include <cstdlib>
#include "CombineHarvester/CombineTools/interface/CombineHarvester.h"
#include "CombineHarvester/CombineTools/interface/Observation.h"
#include "CombineHarvester/CombineTools/interface/Process.h"
#include "CombineHarvester/CombineTools/interface/Utilities.h"
#include "CombineHarvester/CombineTools/interface/Systematics.h"
#include "CombineHarvester/CombineTools/interface/BinByBin.h"

using namespace std;

int main() {
  //! [part1]
  // First define the location of the "auxiliaries" directory where we can
  // source the input files containing the datacard shapes
  string aux_shapes = string(getenv("CMSSW_BASE")) + "/src/auxiliaries/shapes/";

  // Create an empty CombineHarvester instance that will hold all of the
  // datacard configuration and histograms etc.
  ch::CombineHarvester cb;
  // Uncomment this next line to see a *lot* of debug information
  // cb.SetVerbosity(3);

  // Here we will just define two categories for an 13p6TeV analysis. Each entry in
  // the vector below specifies a bin name and corresponding bin_id.

    //! original one 
  ch::Categories cats = {
      {1, "stub4_bx124"},
      {2, "stub4_bx123"},
      {3, "stub4_bx1234"},
      {4, "stub4_bx1222_2tracks"},
      {5, "stub4_bx1122_2tracks"},
      {6, "stub4_bx1112_2tracks"},
      {7, "stub3_bx124_slow"},
      {8, "stub3_bx124_fast"},
      {9, "stub3_bx123_slow"},
      {10, "stub3_bx123_fast"},
      {11, "stub3_bx122_slow_2tracks"},
      {12, "stub3_bx122_fast_2tracks"},
      {13, "stub3_bx112_slow_2tracks"},
      {14, "stub3_bx112_fast_2tracks"},
    };

  // ch::Categories cats = { //for the postfit noncolliding VR
  //     {1, "stub4_bx124"},
  //     {2, "stub4_bx123"},
  //     {3, "stub4_bx1234"},
  //     {4, "stub4_bx1222_2tracks"},
  //     {5, "stub4_bx1122_2tracks"},
  //     {6, "stub4_bx1112_2tracks"},
  //     {7, "stub3_bx124_slow"},
  //     {8, "stub3_bx124_fast"},
  //     {9, "stub3_bx123_slow"},
  //     {10, "stub3_bx123_fast"},
  //     {11, "stub3_bx122_slow_2tracks"},
  //     {12, "stub3_bx122_fast_2tracks"},
  //     {13, "stub3_bx112_slow_2tracks"},
  //     {14, "stub3_bx112_fast_2tracks"},
  //     {15, "stub4_bx1222"},
  //     {16, "stub4_bx1122"},
  //     {17, "stub4_bx1112"},
  //     {18, "stub3_bx122_slow"},
  //     {19, "stub3_bx122_fast"},
  //     {20, "stub3_bx112_slow"},
  //     {21, "stub3_bx112_fast"},
  //   };


  vector<string> masses = {"1000", "1500","2000","2500","3000","3500","4000","4500","5000","5500","6000"};


  cb.AddObservations({"*"}, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, cats);

  vector<string> bkg_procs = {"Fake"};
  cb.AddProcesses({"*"}, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, bkg_procs, cats, false);

  vector<string> sig_procs = {"HSCP_"};
  //vector<string> sig_procs = {"fid0p"};
  //vector<string> sig_procs = {"Gluino_"};
  //vector<string> sig_procs = {"ZPrimeTo2TauPrime_ratio3p0_"};
  cb.AddProcesses(masses, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, sig_procs, cats, true);
  //! [part4]


  //Some of the code for this is in a nested namespace, so
  // we'll make some using declarations first to simplify things a bit.
  using ch::syst::SystMap;
  using ch::syst::era;
  using ch::syst::bin_id;
  using ch::syst::process;


  //! [part5]

  //! [part6]
  cb.cp().signals().AddSyst(cb, "lumi_13p6TeV_2025", "lnN", SystMap<>::init(1.007));
  cb.cp().signals().AddSyst(cb, "QCDscale_V", "lnN", SystMap<>::init(0.99));

  //? Original version (with "tracks")
  cb.cp().bin({"stub4_bx1234","stub4_bx123","stub4_bx1122","stub4_bx1112","stub4_bx1222","stub4_bx124","stub4_bx1122_2tracks","stub4_bx1112_2tracks","stub4_bx1222_2tracks"}).signals().AddSyst(cb, "eff_kbmtf_4stubs", "lnN", SystMap<>::init(1.020));
  cb.cp().bin({"stub3_bx124_slow","stub3_bx124_fast","stub3_bx123_slow","stub3_bx123_fast","stub3_bx112_slow","stub3_bx112_fast","stub3_bx122_slow","stub3_bx122_fast","stub3_bx112_slow_2tracks","stub3_bx112_fast_2tracks","stub3_bx122_slow_2tracks","stub3_bx122_fast_2tracks"}).signals().AddSyst(cb, "eff_kbmtf_3stubs", "lnN", SystMap<>::init(1.015));
  cb.cp().bin({"stub3_bx124_slow","stub3_bx124_fast","stub3_bx123_slow","stub3_bx123_fast","stub3_bx112_slow","stub3_bx112_fast","stub3_bx122_slow","stub3_bx122_fast","stub3_bx112_slow_2tracks","stub3_bx112_fast_2tracks","stub3_bx122_slow_2tracks","stub3_bx122_fast_2tracks"}).signals().AddSyst(cb, "eff_kbmtf_anystub", "lnN", SystMap<>::init(1.01));

  //? NOT ORIGINAL (WITHOUT TRACKS)
  // cb.cp().bin({"stub4_bx1234","stub4_bx123","stub4_bx1122","stub4_bx1112","stub4_bx1222","stub4_bx124"}).signals().AddSyst(cb, "eff_kbmtf_4stubs", "lnN", SystMap<>::init(1.020));
  // cb.cp().bin({"stub3_bx124_slow","stub3_bx124_fast","stub3_bx123_slow","stub3_bx123_fast","stub3_bx112_slow","stub3_bx112_fast","stub3_bx122_slow","stub3_bx122_fast"}).signals().AddSyst(cb, "eff_kbmtf_3stubs", "lnN", SystMap<>::init(1.015));
  // cb.cp().bin({"stub3_bx124_slow","stub3_bx124_fast","stub3_bx123_slow","stub3_bx123_fast","stub3_bx112_slow","stub3_bx112_fast","stub3_bx122_slow","stub3_bx122_fast"}).signals().AddSyst(cb, "eff_kbmtf_anystub", "lnN", SystMap<>::init(1.01));

  auto setNormRange = [&cb](string const& name, double lo, double hi) {
    ch::Parameter *p = cb.GetParameter(name);
    if (!p) { cout << ">> WARNING: no parameter " << name << ", skipping\n"; return; }
    p->set_range_d(lo);
    p->set_range_u(hi);
  };



  cb.cp().bin({"stub4_bx1234"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1234", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx123"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx123", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1122"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1122", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1112"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1112", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1222"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1222", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx124"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx124", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1122_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1122_2tracks", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1112_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1112_2tracks", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1222_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub4_bx1222_2tracks", "rateParam", SystMap<>::init(1.0));

  cb.cp().bin({"stub3_bx124_slow"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx124_slow", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx124_fast"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx124_fast", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx123_slow"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx123_slow", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx123_fast"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx123_fast", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_slow"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx112_slow", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_fast"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx112_fast", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_slow"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx122_slow", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_fast"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx122_fast", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_slow_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx112_slow_2tracks", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_fast_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx112_fast_2tracks", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_slow_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx122_slow_2tracks", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_fast_2tracks"}).process({"Fake"}).AddSyst(cb, "normFake_stub3_bx122_fast_2tracks", "rateParam", SystMap<>::init(1.0));


  cb.cp().bin({"stub4_bx1234"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1234", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx123"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx123", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1122"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1122", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1112"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1112", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1222"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1222", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx124"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx124", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1122_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1122_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1112_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1112_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1222_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub4_bx1222_2tracks", "shape", SystMap<>::init(1.00));

  cb.cp().bin({"stub3_bx124_slow"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx124_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx124_fast"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx124_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx123_slow"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx123_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx123_fast"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx123_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_slow"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx112_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_fast"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx112_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_slow"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx122_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_fast"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx122_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_slow_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx112_slow_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_fast_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx112_fast_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_slow_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx122_slow_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_fast_2tracks"}).process({"Fake"}).AddSyst(cb, "shape_stub3_bx122_fast_2tracks", "shape", SystMap<>::init(1.00));

  //Constraint the normFake nuisance parameter: without it it lands in negative values -> ln(neg) --> -inf 
  setNormRange("normFake_stub4_bx1234",            0.5, 2.0);
  setNormRange("normFake_stub4_bx123",             0.5, 2.0);
  setNormRange("normFake_stub4_bx124",             0.5, 2.0);
  setNormRange("normFake_stub4_bx1122_2tracks",    0.3, 3.0);
  setNormRange("normFake_stub4_bx1112_2tracks",    0.5, 2.0);
  setNormRange("normFake_stub4_bx1222_2tracks",    0.5, 2.0);
  setNormRange("normFake_stub3_bx124_slow",        0.5, 2.0);
  setNormRange("normFake_stub3_bx124_fast",        0.5, 2.0);
  setNormRange("normFake_stub3_bx123_slow",        0.5, 2.0);
  setNormRange("normFake_stub3_bx123_fast",        0.5, 2.0);
  setNormRange("normFake_stub3_bx122_slow_2tracks",0.5, 2.0);
  setNormRange("normFake_stub3_bx122_fast_2tracks",0.5, 2.0);
  setNormRange("normFake_stub3_bx112_slow_2tracks",0.5, 2.0);
  setNormRange("normFake_stub3_bx112_fast_2tracks",0.5, 2.0);


  //! [part7]
  cb.cp().backgrounds().ExtractShapes(
      aux_shapes + "imprKBMTF_Slow_correctNames.root",
      "$BIN/$PROCESS",
      "$BIN/$PROCESS_$SYSTEMATIC");
  cb.cp().signals().ExtractShapes(
      aux_shapes + "imprKBMTF_Slow_correctNames.root",
      "$BIN/$PROCESS$MASS",
      "$BIN/$PROCESS$MASS_$SYSTEMATIC");
  //! [part7]

  // This function modifies every entry to have a standardised bin name of
  // the form: {analysis}_{channel}_{bin_id}_{era}
  // which is commonly used in the hscp analyses
  ch::SetStandardBinNames(cb);
  //! [part8]

  //! [part9]
  // First we generate a set of bin names:
  set<string> bins = cb.bin_set();
  // This method will produce a set of unique bin names by considering all
  // Observation, Process and Systematic entries in the CombineHarvester
  // instance.

  string outputDir = string(getenv("CMSSW_BASE")) + "/src/CombineHarvester/imprKBMTF_Datacard_correctName/";
  system(("mkdir -p " + outputDir).c_str());

  // We create the output root file that will contain all the shapes.
  TFile output((outputDir + "hscp_kbmtf.input.root").c_str(), "RECREATE");

  // Finally we iterate through each bin,mass combination and write a
  // datacard.
  for (auto b : bins) {
    for (auto m : masses) {
      cout << ">> Writing datacard for bin: " << b << " and mass: " << m
           << "\n";
      // We need to filter on both the mass and the mass hypothesis,
      // where we must remember to include the "*" mass entry to get
      // all the data and backgrounds.
      cb.cp().bin({b}).mass({m, "*"}).WriteDatacard(
          outputDir + "/" + b + "_" + m + ".txt", output);
    }
  }
  //! [part9]

}
