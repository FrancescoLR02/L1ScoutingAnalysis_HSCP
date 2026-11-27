DATACARD_DIR="${CMSSW_BASE}/src/CombineHarvester/Datacard"
OUT_DIR="${DATACARD_DIR}/limits"

mkdir -p "${OUT_DIR}"

cd "${DATACARD_DIR}" || exit
#echo "* autoMCStats 0.0" | tee -a hscp_kbmtf_*.txt


   #stub3_bx122_fast=hscp_kbmtf_12_13p6TeV_3000.txt \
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
   stub3_bx123_fast=hscp_kbmtf_10_13p6TeV_3000.txt > "${OUT_DIR}/impacts.txt"
   # stub3_bx122_slow_2tracks=hscp_kbmtf_11_13p6TeV_3000.txt \
   # stub3_bx122_fast_2tracks=hscp_kbmtf_12_13p6TeV_3000.txt \
   # stub3_bx112_slow_2tracks=hscp_kbmtf_13_13p6TeV_3000.txt \
   # stub3_bx112_fast_2tracks=hscp_kbmtf_14_13p6TeV_3000.txt > 


combine -M AsymptoticLimits -d "${OUT_DIR}/impacts.txt" -m 3000 -t -1 --run blind
