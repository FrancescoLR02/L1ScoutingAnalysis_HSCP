Reproducing EXO-25-010
======================

This README describes, step by step, how to run the complete analysis pipeline of the HSCP search on the 2025 L1 Scouting **Selection** stream (L1DS) dataset.

**NOTE**: For reference, my full working area is on CERNBox (read-only; contact me if you cannot access it):

```
cd /eos/user/f/flarover/
```

The main folder is **HSCP_2025**, which contains the full HSCP pipeline:

- *Simulation*: code to simulate Z→μμ (DY) and HSCP events (Step 1).
- *KBMTF*: the original KBMTF emulator.
- *reKBMTF*: Cécile's KBMTF implementation with integer propagation (see Cécile's Analysis Note).
- *modKBMTF*: the **improved KBMTF**. It starts from Cécile's implementation and adds the floating-point propagation and the misalignment correction directly inside the KBMTF reconstruction (Step 2).
- *HSCPanalysis*: the content of this repository, with the scripts that skim the events and classify them into the 14 categories (Steps 3 and 4).
- *COMBINE*: the scripts for the statistical analysis (Step 5).

> **Naming warning:** in the thesis, Cécile's implementation is called *modKBMTF*. In the code, however, **`reKBMTF` always refers to Cécile's implementation, and `modKBMTF` always refers to the improved KBMTF**. Sorry for the confusion.

the data used for the analysis is in the folder DATA/AnalysisHSCP. Here 
- *modKBMTF* contains all the data for the improved algorithm
- *reKBMTF* contains all the data for Cécile's algorithm

the content is a bit messy, but the folder in 
```
cp /eos/user/f/flarover/DATA/AnalysisHSCP/modKBMTF/HaddSkim
```
contains all the skimmed files from 2025 analysis (87.8 fb^{-1}), while 
```
cp /eos/user/f/flarover/DATA/AnalysisHSCP/modKBMTF/Combine
```

contains all the .root files explained in Step 5, necessary for the creation of the datacards

### Before starting

Most of the steps below (`dasgoclient`, `xrdcp`, `crab`, reading remote files) need a valid grid proxy:

```
voms-proxy-init --voms cms --valid 192:00
```


Step 1: Signal generation
-------------------------

The HSCP (and DY) signal simulation is explained in detail in Cécile's repository. I did not change those files, but a copy of all of them is in the `SimHSCP` folder (see Step 3.1). Cécile's instructions are here:

https://github.com/cecilecaillol/HSCP_generation/tree/main

**NOTE**: it is best to run Cécile's instructions from AFS, not from EOS.

The output of this step (the simulated HSCP samples) is the input to the simulation workflow of Step 2.


Step 2: Rerun the improved KBMTF algorithm with stubs from different BXs on data and MC
---------------------------------------------------------------------------------------

The improved algorithm applies the double propagation and the misalignment correction factor directly inside the KBMTF algorithm. The way the correction is computed is explained in detail in the Master's thesis.

This step takes the data (or the simulated HSCPs from Step 1) and reruns the KBMTF algorithm with stubs from a customizable range of bunch crossings (BXs). It produces ntuples containing the L1 muons, the default KBMTF tracks and the modified KBMTF tracks. For the modified KBMTF tracks, information on the individual stubs (for example their BX) is also stored.

The checkout below installs the modified KBMTF code:

```
mkdir improvedKBMTF
cd improvedKBMTF
cmsrel CMSSW_15_0_10
cd CMSSW_15_0_10/src/
cmsenv
git cms-init
git cms-checkout-topic -u FrancescoLR02:modKBMTF
scram b -j 8
cd L1TriggerScouting/Utilities/python
```


### Finding the data

An overview of the fills collected in 2025 is available on CMSOMS:

https://cmsoms.cern.ch/cms/run_3/pp_fills_2025

For the thesis I used a total of 87.8 fb<sup>-1</sup>, from fill **10905** to fill **11245**.

The list of files for each **run** can be retrieved with:

```
dasgoclient --limit=0 --query="file dataset=/L1ScoutingSelection/Run2025G-v1/L1SCOUT run=XXXXXX"
```

where `XXXXXX` is a run number taken from CMSOMS. Make sure the era in the dataset name (`Run2025G` in this example) matches the era of the run. All the available eras can be listed with:

```
dasgoclient --query="dataset=/L1ScoutingSelection/Run2025*/L1SCOUT"
```

For example, run 398600 belongs to Run2025G:

```
dasgoclient --limit=0 --query="file dataset=/L1ScoutingSelection/Run2025G-v1/L1SCOUT run=398600"
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/18478b8a-48a0-4791-9200-81af922ff6fb.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/1fb7f8f8-d96c-43a0-a76c-6e7d976ea749.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/3a7200bb-5d14-4dd3-9568-14f8bdd4ad48.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/5b4c49ce-8e5f-4055-b1fa-d7230f02fb80.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/626aa28b-b5c2-43ca-90b9-bd1278f8b8cf.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/9f8e9c75-a433-40c2-a886-2aebb693bcba.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/77bfb3db-5933-4ece-9d13-567820f11454.root
/store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/6bade5ac-03a7-4c31-9bb9-d8b15b289020.root
```

These paths are logical file names: they must be prefixed with an XRootD redirector (`root://cms-xrd-global.cern.ch/`) to be read or copied.

A file can be copied to your EOS space with `xrdcp` (source first, destination second). I don't recommend copying many files, but I always kept one locally to test the algorithms:

```
xrdcp root://cms-xrd-global.cern.ch//store/data/Run2025G/L1ScoutingSelection/L1SCOUT/v1/000/398/600/00000/6bade5ac-03a7-4c31-9bb9-d8b15b289020.root /eos/user/<initial>/<username>/test.root
```


### Running on data

To run the improved KBMTF algorithm *locally* on a single data file:

```
cd improvedKBMTF/CMSSW_15_0_10/src/L1TriggerScouting/Utilities/python
cmsRun kbmtFlatTableProducerSlow_cfg.py inputFiles=file:inputFilePath.root outputFile=file:outputFilePath.root
```

A remote file can also be read directly, without copying it, using `inputFiles=root://cms-xrd-global.cern.ch//store/data/...`.

**NOTE**: `kbmtFlatTableProducerSlow_cfg.py` has the option `Iter = False`. Setting it to `True` runs the KBMTF twice, recomputing the curvature of the track from the estimated speed of the particle. I don't recommend using it: it increases the background considerably.

To process the full dataset with CRAB, first edit `crabConfigData.py` (in the same folder), setting the run range to analyze and the input/output paths, then submit:

```
crab submit crabConfigData.py
crab status -d <crab_project_directory>
```


### Running on simulation

To run the improved KBMTF algorithm *locally* on a simulated file (from Step 1):

```
cd improvedKBMTF/CMSSW_15_0_10/src/L1TriggerScouting/Utilities/python
cmsRun kbmtFlatTableProducerSimulation_cfg.py inputFiles=file:inputFilePath.root outputFile=file:outputFilePath.root
```


Step 3: Skim the ntuples
------------------------

This step runs on the ntuples from Step 2 using RDataFrame. It computes higher-level quantities (such as the BX pattern of each track, or whether a BX is a colliding one) and, for data, keeps only the events with at least one track spanning more than one BX. For the MC all events are kept, since the samples are small.

Setup:

```
mkdir HSCPanalysis
cd HSCPanalysis
cmsrel CMSSW_15_0_10
cd CMSSW_15_0_10/src/
cmsenv
git cms-init
git clone -b hscp https://github.com/FrancescoLR02/L1ScoutingAnalysis_HSCP.git L1ScoutingAnalysisRDataFrame
scram b -j 8
cd L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/scripts
```

The repository must be cloned into a folder named `L1ScoutingAnalysisRDataFrame`, because the code expects this name.

Data are skimmed with:

```
python3 ModFinalSelection_SlowData.py input.root output.root
```

Some tracks can be duplicated. To remove the duplicates, compile and run the following script on the skimmed output:

```
./Make.sh RemoveDuplicate.cc
./RemoveDuplicate.exe input.root output.root
```

MC samples are skimmed with:

```
python3 ModFinalSelection_SlowNoFilter.py input.root output.root
```

**NOTE**: the `NtupleAnalyzer/scripts` folder contains many other scripts. Only the ones mentioned in this README are needed for the analysis. The others are tests, or were used during my work to compute the misalignment correction. I don't recommend looking at them: some are messy or overcomplicated, and they are not needed to reproduce the analysis.


Step 3.1: Running the skimming and cleaning with HTCondor
---------------------------------------------------------

With HTCondor, many jobs can be submitted to the batch cluster in parallel, which makes the analysis much faster. Unfortunately, the HTCondor scripts cannot be run from EOS: they must be run from your private AFS space.

```
cd /afs/cern.ch/user/<initial>/<username>/
git clone https://github.com/FrancescoLR02/HTCondor_scripts.git
cd HTCondor_scripts
```

On lxplus your home directory is already on AFS, so `cd ~` takes you to the same place. AFS space is small: make sure the job outputs are written to EOS.

All the scripts are useful, but the naming convention is a bit messy. The main rules are:

1. Names starting with `lxbatch` submit jobs to HTCondor.
2. `modKBMTF` / `reKBMTF` in the name: the script uses the improved KBMTF or Cécile's implementation, respectively.
3. `SIM` in the name: the script processes simulated samples.
4. `DY` in the name: the script analyzes the DY samples (either simulation or data).
5. Names ending with `_complete`: the script processes the data directly in blocks. **I recommend using the scripts ending with `_complete`.**

As a rule of thumb, all the scripts are very versatile. The most complete one is:

```
lxbatch_modKBMTF_complete.py
```

Inside it you can select the skimming script, the duplicate-removal script and the list of folders to analyze. Before running, edit the input/output paths and the path to your CMSSW area. All the scripts are run in the same way:

```
python3 <script>
```

The status of the submitted jobs can be checked with `condor_q`.

**NOTE**: the `SimHSCP` folder contains all the scripts to generate the HSCP and DY samples. To use them, follow the instructions in Cécile's repository:
https://github.com/cecilecaillol/HSCP_generation/tree/main


Step 4: Event selection and categorization
------------------------------------------

To apply the selection and build the categories, from the `NtupleAnalyzer/scripts` folder:

```
./Make.sh ModSlowAnalysis_classification.cc
./ModSlowAnalysis_classification.exe input.root output.root <name>
```

where `<name>` is the label of the processed sample. This script applies the d<sub>xy</sub> selection defined in the thesis, which keeps 99% of the signal.

The same AFS folder from Step 3.1 also contains a script to run the classification on HTCondor:

```
cd /afs/cern.ch/user/<initial>/<username>/HTCondor_scripts
python3 lxbatch_doClassification.py
```


Step 5: Statistical analysis with COMBINE
-----------------------------------------

Once the events have been categorized (Step 4), the background estimate is computed from data with:

```
python3 CreateFake.py inputDATAPath.root outputPath.root
```

At this point, before starting the statistical analysis, the following files should be available:

1. The **data** file, with the events grouped into categories (output of `ModSlowAnalysis_classification.cc`).
2. The **fake** (background) file, output of `CreateFake.py`.
3. The **signal simulations**, from 1 TeV to 6 TeV in 500 GeV steps, grouped into categories.

These files are merged into a single ROOT file with `hadd`:

```
hadd shapes.root data.root fake.root signal_*.root
```

In my pipeline all the shapes are saved in:

```
/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/auxiliaries/shapes
```

The instructions to install Combine and CombineHarvester are here:
https://github.com/cms-analysis/CombineHarvester?tab=readme-ov-file#quick-start

All the scripts I used with Combine are in **L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/scripts/COMBINE_scripts** and can be copied into the CombineHarvester folder. For reference, my folder structure is here:

```
/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester
```

The pipeline continues by creating the datacards with **Slow.cpp**. Since it is a C++ file, the folder must be recompiled with `scram b` every time it is modified. Once the datacards are created, the scripts in **L1ScoutingAnalysisRDataFrame/NtupleAnalyzer/scripts/COMBINE_scripts** can be used to run the statistical analysis.
