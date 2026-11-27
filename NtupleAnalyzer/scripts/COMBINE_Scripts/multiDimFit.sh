#!/usr/bin/env bash

# 1. Define paths (using absolute paths)
DATACARD_DIR="${CMSSW_BASE}/src/CombineHarvester/OutputDatacard"
OUT_DIR="${DATACARD_DIR}/Workspace" 
EXE_DIR="/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/AnalysisHSCP/bin"
PLOT_DIR="/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/AnalysisHSCP/bin/Plots"

# Create output directories if they don't exist
mkdir -p "${OUT_DIR}"
mkdir -p "${PLOT_DIR}"

for i in {1..14}; do
   echo "================================================"
   echo " Processing Category: hscp_kbmtf_${i} "
   echo "================================================"


   combineCards.py "${DATACARD_DIR}/hscp_kbmtf_${i}_13p6TeV_3000.txt" > "${OUT_DIR}/hscp_kbmtf_${i}.txt"
   text2workspace.py "${OUT_DIR}/hscp_kbmtf_${i}.txt" -o "${OUT_DIR}/hscp_kbmtf_${i}.root" -m 3000

   cd "${PLOT_DIR}" || exit   
   combine -M MultiDimFit "${OUT_DIR}/hscp_kbmtf_${i}.root" --algo grid --points 50 --setParameterRanges r=-1,2 -m 3000 -n ".scan_${i}"

   plot1DScan.py "higgsCombine.scan_${i}.MultiDimFit.mH3000.root" -o "scan_${i}"

done

echo "=== Processing Complete! All scans saved to: ${PLOT_DIR} ==="