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


  //   //! original one 
  ch::Categories cats = {
      {1, "stub4_bx124_fail"},
      {2, "stub4_bx123_fail"},
      {3, "stub4_bx1234_fail"},
      {4, "stub4_bx1222_2tracks_fail"},
      {5, "stub4_bx1122_2tracks_fail"},
      {6, "stub4_bx1112_2tracks_fail"},
      {7, "stub3_bx124_slow_fail"},
      {8, "stub3_bx124_fast_fail"},
      {9, "stub3_bx123_slow_fail"},
      {10, "stub3_bx123_fast_fail"},
      {11, "stub3_bx122_slow_2tracks_fail"},
      {12, "stub3_bx122_fast_2tracks_fail"},
      {13, "stub3_bx112_slow_2tracks_fail"},
      {14, "stub3_bx112_fast_2tracks_fail"},
      // {15, "stub3_bx124_slow_2tracks_fail"},
      // {16, "stub3_bx124_fast_2tracks_fail"},
      // {17, "stub3_bx123_slow_2tracks_fail"},
      // {18, "stub3_bx123_fast_2tracks_fail"},
    };

  // ch::Categories cats = { //for the postfit noncolliding VR
  //     {1, "stub4_bx124_fail"},
  //     {2, "stub4_bx123_fail"},
  //     {3, "stub4_bx1234_fail"},
  //     {4, "stub4_bx1222_2tracks_fail"},
  //     {5, "stub4_bx1122_2tracks_fail"},
  //     {6, "stub4_bx1112_2tracks_fail"},
  //     {7, "stub3_bx124_slow_fail"},
  //     {8, "stub3_bx124_fast_fail"},
  //     {9, "stub3_bx123_slow_fail"},
  //     {10, "stub3_bx123_fast_fail"},
  //     {11, "stub3_bx122_slow_2tracks_fail"},
  //     {12, "stub3_bx122_fast_2tracks_fail"},
  //     {13, "stub3_bx112_slow_2tracks_fail"},
  //     {14, "stub3_bx112_fast_2tracks_fail"},
  //     {15, "stub4_bx1222_fail"},
  //     {16, "stub4_bx1122_fail"},
  //     {17, "stub4_bx1112_fail"},
  //     {18, "stub3_bx122_slow_fail"},
  //     {19, "stub3_bx122_fast_fail"},
  //     {20, "stub3_bx112_slow_fail"},
  //     {21, "stub3_bx112_fast_fail"},
  //   };

  vector<string> masses = {"1000", "1500","2000","2500","3000","3500","4000","4500","5000","5500","6000"};


  cb.AddObservations({"*"}, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, cats);

  vector<string> bkg_procs = {"Fake"};
  cb.AddProcesses({"*"}, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, bkg_procs, cats, false);

  vector<string> sig_procs = {"HSCP_"};
  //vector<string> sig_procs = {"fid0p"};
  //vector<string> sig_procs = {"GluinoBall"};
  //vector<string> sig_procs = {"ZPrimeTo2TauPrime_ratio3p0_"};
  cb.AddProcesses(masses, {"hscp"}, {"13p6TeV"}, {"kbmtf"}, sig_procs, cats, true);
  //! [part4]


  //Some of the code for this is in a nested namespace, so
  // we'll make some using declarations first to simplify things a bit.
  using ch::syst::SystMap;
  using ch::syst::era;
  using ch::syst::bin_id;
  using ch::syst::process;


  //! [part6]
  cb.cp().signals().AddSyst(cb, "lumi_13p6TeV_2024", "lnN", SystMap<>::init(1.007));
  cb.cp().signals().AddSyst(cb, "QCDscale_V", "lnN", SystMap<>::init(0.99));

  //? Original version (with "tracks")
  cb.cp().bin({"stub4_bx1234_fail","stub4_bx123_fail","stub4_bx1122_fail","stub4_bx1112_fail","stub4_bx1222_fail","stub4_bx124_fail","stub4_bx1122_2tracks_fail","stub4_bx1112_2tracks_fail","stub4_bx1222_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_4stubs_fail", "lnN", SystMap<>::init(1.020));
  cb.cp().bin({"stub3_bx124_slow_fail","stub3_bx124_fast_fail","stub3_bx123_slow_fail","stub3_bx123_fast_fail","stub3_bx112_slow_fail","stub3_bx112_fast_fail","stub3_bx122_slow_fail","stub3_bx122_fast_fail","stub3_bx112_slow_2tracks_fail","stub3_bx112_fast_2tracks_fail","stub3_bx122_slow_2tracks_fail","stub3_bx122_fast_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_3stubs_fail", "lnN", SystMap<>::init(1.015));
  cb.cp().bin({"stub3_bx124_slow_fail","stub3_bx124_fast_fail","stub3_bx123_slow_fail","stub3_bx123_fast_fail","stub3_bx112_slow_fail","stub3_bx112_fast_fail","stub3_bx122_slow_fail","stub3_bx122_fast_fail","stub3_bx112_slow_2tracks_fail","stub3_bx112_fast_2tracks_fail","stub3_bx122_slow_2tracks_fail","stub3_bx122_fast_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_anystub_fail", "lnN", SystMap<>::init(1.01));

  // cb.cp().bin({"stub4_bx1234_fail","stub4_bx123_fail","stub4_bx1122_fail","stub4_bx1112_fail","stub4_bx1222_fail","stub4_bx124_fail","stub4_bx1122_2tracks_fail","stub4_bx1112_2tracks_fail","stub4_bx1222_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_4stubs_fail", "lnN", SystMap<>::init(1.020));
  // cb.cp().bin({"stub3_bx124_slow_fail","stub3_bx124_fast_fail","stub3_bx123_slow_fail","stub3_bx123_fast_fail","stub3_bx112_slow_fail","stub3_bx112_fast_fail","stub3_bx122_slow_fail","stub3_bx122_fast_fail","stub3_bx112_slow_2tracks_fail","stub3_bx112_fast_2tracks_fail","stub3_bx122_slow_2tracks_fail","stub3_bx122_fast_2tracks_fail, stub3_bx124_slow_2tracks_fail, stub3_bx124_fast_2tracks_fail, stub3_bx123_slow_2tracks_fail, stub3_bx123_fast_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_3stubs_fail", "lnN", SystMap<>::init(1.015));
  // cb.cp().bin({"stub3_bx124_slow_fail","stub3_bx124_fast_fail","stub3_bx123_slow_fail","stub3_bx123_fast_fail","stub3_bx112_slow_fail","stub3_bx112_fast_fail","stub3_bx122_slow_fail","stub3_bx122_fast_fail","stub3_bx112_slow_2tracks_fail","stub3_bx112_fast_2tracks_fail","stub3_bx122_slow_2tracks_fail","stub3_bx122_fast_2tracks_fail, stub3_bx124_slow_2tracks_fail, stub3_bx124_fast_2tracks_fail, stub3_bx123_slow_2tracks_fail, stub3_bx123_fast_2tracks_fail"}).signals().AddSyst(cb, "CMS_EXO25010_eff_kbmtf_anystub_fail", "lnN", SystMap<>::init(1.01));




  auto setNormRange = [&cb](string const& name, double lo, double hi) {
    ch::Parameter *p = cb.GetParameter(name);
    if (!p) { cout << ">> WARNING: no parameter " << name << ", skipping\n"; return; }
    p->set_range_d(lo);
    p->set_range_u(hi);
  };


  cb.cp().bin({"stub4_bx1234_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1234_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx123_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx123_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1122_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1122_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1112_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1112_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1222_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1222_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx124_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx124_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1122_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1122_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1112_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1112_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub4_bx1222_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub4_bx1222_2tracks_fail", "rateParam", SystMap<>::init(1.0));

  cb.cp().bin({"stub3_bx124_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx124_slow_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx124_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx124_fast_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx123_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx123_slow_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx123_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx123_fast_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx112_slow_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx112_fast_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx122_slow_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx122_fast_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx112_slow_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx112_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx112_fast_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx122_slow_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  cb.cp().bin({"stub3_bx122_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx122_fast_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  //!NEW
  // cb.cp().bin({"stub3_bx124_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx124_slow_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  // cb.cp().bin({"stub3_bx124_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx124_fast_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  // cb.cp().bin({"stub3_bx123_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx123_slow_2tracks_fail", "rateParam", SystMap<>::init(1.0));
  // cb.cp().bin({"stub3_bx123_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_normFake_stub3_bx123_fast_2tracks_fail", "rateParam", SystMap<>::init(1.0));

  //Constraint the normFake nuisance parameter: without it it lands in negative values -> ln(neg) --> -inf 
  setNormRange("CMS_EXO25010_normFake_stub4_bx1234_fail",            0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub4_bx123_fail",             0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub4_bx124_fail",             0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub4_bx1122_2tracks_fail",    0.3, 3.0);
  setNormRange("CMS_EXO25010_normFake_stub4_bx1112_2tracks_fail",    0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub4_bx1222_2tracks_fail",    0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx124_slow_fail",        0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx124_fast_fail",        0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx123_slow_fail",        0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx123_fast_fail",        0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx122_slow_2tracks_fail",0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx122_fast_2tracks_fail",0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx112_slow_2tracks_fail",0.5, 2.0);
  setNormRange("CMS_EXO25010_normFake_stub3_bx112_fast_2tracks_fail",0.5, 2.0);
  //!NEW
  // setNormRange("CMS_EXO25010_normFake_stub3_bx124_slow_2tracks_fail",0.5, 2.0);
  // setNormRange("CMS_EXO25010_normFake_stub3_bx124_fast_2tracks_fail",0.5, 2.0);
  // setNormRange("CMS_EXO25010_normFake_stub3_bx123_slow_2tracks_fail",0.5, 2.0);
  // setNormRange("CMS_EXO25010_normFake_stub3_bx123_fast_2tracks_fail",0.5, 2.0);


  cb.cp().bin({"stub4_bx1234_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1234", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx123_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx123", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1122_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1122", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1112_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1112", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1222_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1222", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx124_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx124", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1122_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1122_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1112_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1112_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub4_bx1222_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub4_bx1222_2tracks", "shape", SystMap<>::init(1.00));

  cb.cp().bin({"stub3_bx124_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx124_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx124_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx124_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx123_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx123_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx123_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx123_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx112_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx112_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_slow_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx122_slow", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_fast_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx122_fast", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx112_slow_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx112_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx112_fast_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx122_slow_2tracks", "shape", SystMap<>::init(1.00));
  cb.cp().bin({"stub3_bx122_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx122_fast_2tracks", "shape", SystMap<>::init(1.00));
  //!NEW
  // cb.cp().bin({"stub3_bx124_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx124_slow_2tracks", "shape", SystMap<>::init(1.00));
  // cb.cp().bin({"stub3_bx124_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx124_fast_2tracks", "shape", SystMap<>::init(1.00));
  // cb.cp().bin({"stub3_bx123_slow_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx123_slow_2tracks", "shape", SystMap<>::init(1.00));
  // cb.cp().bin({"stub3_bx123_fast_2tracks_fail"}).process({"Fake"}).AddSyst(cb, "CMS_EXO25010_shape_stub3_bx123_fast_2tracks", "shape", SystMap<>::init(1.00));


  //! [part7]
  cb.cp().backgrounds().ExtractShapes(
      aux_shapes + "imprKBMTF_Slow.root",
      "$BIN/$PROCESS",
      "$BIN/$PROCESS_$SYSTEMATIC");
  cb.cp().signals().ExtractShapes(
      aux_shapes + "imprKBMTF_Slow.root",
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

  string outputDir = string(getenv("CMSSW_BASE")) + "/src/CombineHarvester/imprKBMTF_Datacard_fail/";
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
