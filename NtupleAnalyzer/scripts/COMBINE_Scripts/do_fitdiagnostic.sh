#!/usr/bin/env bash

# 1. Define paths (using absolute paths)
DATACARD_DIR="${CMSSW_BASE}/src/CombineHarvester/AddedTracksDatacard"
OUT_DIR="${DATACARD_DIR}/Workspace" 
EXE_DIR="/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/AnalysisHSCP/bin"
PLOT_DIR="/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/AnalysisHSCP/bin/FitDiagnostic_6000"

mkdir -p "${OUT_DIR}"
mkdir -p "${PLOT_DIR}"

for i in {1..14}; do


   combineCards.py "${DATACARD_DIR}/hscp_kbmtf_${i}_13p6TeV_6000.txt" > "${OUT_DIR}/hscp_kbmtf_${i}.txt"
   text2workspace.py "${OUT_DIR}/hscp_kbmtf_${i}.txt" -o "${OUT_DIR}/hscp_kbmtf_${i}.root" -m 6000

   cd "${PLOT_DIR}" || exit   
   mkdir -p "hscp_${i}"

   cd "hscp_${i}" || exit

   combine -M FitDiagnostics "${OUT_DIR}/hscp_kbmtf_${i}.root" --expectSignal=0 --rMin -1 -m 6000 --plots

   #combine -M MultiDimFit "${OUT_DIR}/hscp_kbmtf_${i}.root" --algo grid --points 50 --setParameterRanges r=-1,2 -m 6000 -n ".scan_${i}"


done