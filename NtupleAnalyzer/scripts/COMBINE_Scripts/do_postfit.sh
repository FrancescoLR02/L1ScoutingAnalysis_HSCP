#!/bin/bash

# 1. Define your paths
DATACARD_DIR="${CMSSW_BASE}/src/CombineHarvester/imprKBMTF_Datacard"
OUT_DIR="${DATACARD_DIR}/PostFitResults_3000" 

# Create the output directory if it doesn't exist
mkdir -p "${OUT_DIR}"

# Go to where the cards are to inject the stats directive
cd "${DATACARD_DIR}" || exit
#echo "* autoMCStats 0.0" | tee -a hscp_kbmtf_*.txt

combineCards.py stub4_bx124=hscp_kbmtf_1_13p6TeV_3000.txt \
                  stub4_bx123=hscp_kbmtf_2_13p6TeV_3000.txt \
                 stub4_bx1234=hscp_kbmtf_3_13p6TeV_3000.txt \
                  stub4_bx1222=hscp_kbmtf_4_13p6TeV_3000.txt \
                  stub4_bx1122=hscp_kbmtf_5_13p6TeV_3000.txt \
                  stub4_bx1112=hscp_kbmtf_6_13p6TeV_3000.txt \
                  stub3_bx124_slow=hscp_kbmtf_7_13p6TeV_3000.txt \
                 stub3_bx124_fast=hscp_kbmtf_8_13p6TeV_3000.txt \
                  stub3_bx123_slow=hscp_kbmtf_9_13p6TeV_3000.txt \
                 stub3_bx123_fast=hscp_kbmtf_10_13p6TeV_3000.txt \
                  stub3_bx122_slow=hscp_kbmtf_11_13p6TeV_3000.txt \
                  stub3_bx122_fast=hscp_kbmtf_12_13p6TeV_3000.txt \
                  stub3_bx112_slow=hscp_kbmtf_13_13p6TeV_3000.txt \
                  stub3_bx112_fast=hscp_kbmtf_14_13p6TeV_3000.txt > "${OUT_DIR}/myfid3000.txt"


cp hscp_kbmtf.input.root "${OUT_DIR}/"

cd "${OUT_DIR}" || exit

echo "Generating workspace in ${OUT_DIR}..."
text2workspace.py myfid3000.txt -m 3000

combine -M FitDiagnostics myfid3000.root --expectSignal=1 --rMin -1 -m 3000

cp fitDiagnosticsTest.root fitDiagnosticsTestFinalFid.root

PostFitShapesFromWorkspace --output postfit_fid.root -f fitDiagnosticsTestFinalFid.root:fit_b --postfit=true -d myfid3000.txt -w myfid3000.root -m 3000