
DATACARD_DIR="${CMSSW_BASE}/src/CombineHarvester/imprKBMTF_Datacard_correctName"
OUT_DIR="${DATACARD_DIR}/Impacts_3000_blinded"

mkdir -p "${OUT_DIR}"

cd "${DATACARD_DIR}" || exit
echo "* autoMCStats 0.0" | tee -a hscp_kbmtf_*.txt


combineCards.py \
   stub4_bx124=hscp_kbmtf_1_13p6TeV_3000.txt \
   stub4_bx123=hscp_kbmtf_2_13p6TeV_3000.txt \
   stub4_bx1234=hscp_kbmtf_3_13p6TeV_3000.txt \
   stub4_bx1222_2tracks=hscp_kbmtf_4_13p6TeV_3000.txt \
   stub4_bx1122_2tracks=hscp_kbmtf_5_13p6TeV_3000.txt \
   stub4_bx1112_2tracks=hscp_kbmtf_6_13p6TeV_3000.txt \
   stub3_bx124_slow=hscp_kbmtf_7_13p6TeV_3000.txt \
   stub3_bx124_fast=hscp_kbmtf_8_13p6TeV_3000.txt \
   stub3_bx123_slow=hscp_kbmtf_9_13p6TeV_3000.txt \
   stub3_bx123_fast=hscp_kbmtf_10_13p6TeV_3000.txt \
   stub3_bx122_slow_2tracks=hscp_kbmtf_11_13p6TeV_3000.txt \
   stub3_bx122_fast_2tracks=hscp_kbmtf_12_13p6TeV_3000.txt \
   stub3_bx112_slow_2tracks=hscp_kbmtf_13_13p6TeV_3000.txt \
   stub3_bx112_fast_2tracks=hscp_kbmtf_14_13p6TeV_3000.txt > "${OUT_DIR}/impacts.txt"



cp hscp_kbmtf.input.root "${OUT_DIR}/"


cd "${OUT_DIR}" || exit



text2workspace.py impacts.txt -m 3000

combineTool.py -M Impacts -d impacts.root -m 3000 -n t1 -t -1 --doInitialFit --expectSignal=1 --rMin -3 --rMax 2 --robustFit 1 --cminDefaultMinimizerStrategy 0
combineTool.py -M Impacts -d impacts.root -m 3000 -n t1 -t -1 --doFits       --expectSignal=1 --rMin -3 --rMax 2 --robustFit 1 --cminDefaultMinimizerStrategy 0
combineTool.py -M Impacts -d impacts.root -m 3000 -n t1 -t -1 -o impacts.json
plotImpacts.py -i impacts.json -o impacts_asimov --cms-label "Private work"