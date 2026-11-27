#!/bin/bash

# Save the starting directory so we can use absolute paths
BASE_DIR=/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/reDatacard_2025
cd "${CMSSW_BASE}/src/CombineHarvester/reDatacard_2025" || exit
echo "* autoMCStats 10" | tee -a hscp_kbmtf_*.txt

rm -rf datacards
mkdir -p datacards

# ====================================================================
# 1. INDIVIDUAL CATEGORIES
# ====================================================================
for cat in "kbmtf_1" "kbmtf_2" "kbmtf_3" "kbmtf_4" "kbmtf_5" "kbmtf_6" "kbmtf_7" "kbmtf_8" "kbmtf_9" "kbmtf_10" "kbmtf_11" "kbmtf_12" "kbmtf_13" "kbmtf_14"; do
#for cat in "kbmtf_1" "kbmtf_2" "kbmtf_3" "kbmtf_4" "kbmtf_5" "kbmtf_6" "kbmtf_7" "kbmtf_8" "kbmtf_9" "kbmtf_10" "kbmtf_11" "kbmtf_12" "kbmtf_13"; do
  echo "Processing datacards/${cat}"
  mkdir -p "datacards/${cat}"
  cp hscp_${cat}_13p6TeV_*.txt "datacards/${cat}/"
  cp hscp_kbmtf.input.root "datacards/${cat}/"
  
  # Move INTO the subfolder
  cd "datacards/${cat}" || exit
  
  for mass in 1000 1500 2000 2500 3000 3500 4000 4500 5000 5500 6000; do
  #for mass in 1000 2000 3000 4000 5000 6000; do
    combineTool.py -M AsymptoticLimits -d "hscp_${cat}_13p6TeV_${mass}.txt" -m ${mass} -n "_${cat}_m${mass}" --run blind
  done
  
  # Collect limits directly inside the subfolder
  combineTool.py -M CollectLimits higgsCombine_${cat}_*.root --use-dirs -o "limits_${cat}.json"
  
  # Return to base directory
  cd "${BASE_DIR}" || exit
done



# # ====================================================================
# # 2. COMBINED CATEGORIES
# # ====================================================================
for mass in 1000 1500 2000 2500 3000 3500 4000 4500 5000 5500 6000; do
#for mass in 3000 3500 4000 4500 5000 5500 6000; do
   # --- 4 STUBS ---
   mkdir -p datacards/cmb_4stubs
   cd datacards/cmb_4stubs || exit
   # Use absolute paths for combineCards so relative root files don't break
   combineCards.py \
      "${BASE_DIR}/datacards/kbmtf_1/hscp_kbmtf_1_13p6TeV_${mass}.txt" \
      "${BASE_DIR}/datacards/kbmtf_2/hscp_kbmtf_2_13p6TeV_${mass}.txt" \
      "${BASE_DIR}/datacards/kbmtf_3/hscp_kbmtf_3_13p6TeV_${mass}.txt" \
      "${BASE_DIR}/datacards/kbmtf_4/hscp_kbmtf_4_13p6TeV_${mass}.txt" \
      "${BASE_DIR}/datacards/kbmtf_5/hscp_kbmtf_5_13p6TeV_${mass}.txt" \
      "${BASE_DIR}/datacards/kbmtf_6/hscp_kbmtf_6_13p6TeV_${mass}.txt" \
       > "hscp_cmb_4stubs_13p6TeV_${mass}.txt"
   
   combineTool.py -M AsymptoticLimits -d "hscp_cmb_4stubs_13p6TeV_${mass}.txt" -m ${mass} -n "_cmb_4stubs_m${mass}" --run blind --rAbsAcc 1e-6 --rRelAcc 1e-4
   cd "${BASE_DIR}" || exit

   # --- 3 STUBS ---
   mkdir -p datacards/cmb_3stubs
   cd datacards/cmb_3stubs || exit
   combineCards.py \
    "${BASE_DIR}/datacards/kbmtf_7/hscp_kbmtf_7_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_8/hscp_kbmtf_8_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_9/hscp_kbmtf_9_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_10/hscp_kbmtf_10_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_11/hscp_kbmtf_11_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_12/hscp_kbmtf_12_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_13/hscp_kbmtf_13_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_14/hscp_kbmtf_14_13p6TeV_${mass}.txt" \
       > "hscp_cmb_3stubs_13p6TeV_${mass}.txt"
   
   combineTool.py -M AsymptoticLimits -d "hscp_cmb_3stubs_13p6TeV_${mass}.txt" -m ${mass} -n "_cmb_3stubs_m${mass}" --run blind --rAbsAcc 1e-6 --rRelAcc 1e-4
   cd "${BASE_DIR}" || exit

   # --- ALL CMB ---
   mkdir -p datacards/cmb
   cd datacards/cmb || exit
   combineCards.py \
       "${BASE_DIR}/datacards/kbmtf_1/hscp_kbmtf_1_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_2/hscp_kbmtf_2_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_3/hscp_kbmtf_3_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_4/hscp_kbmtf_4_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_5/hscp_kbmtf_5_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_6/hscp_kbmtf_6_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_7/hscp_kbmtf_7_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_8/hscp_kbmtf_8_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_9/hscp_kbmtf_9_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_10/hscp_kbmtf_10_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_11/hscp_kbmtf_11_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_12/hscp_kbmtf_12_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_13/hscp_kbmtf_13_13p6TeV_${mass}.txt" \
       "${BASE_DIR}/datacards/kbmtf_14/hscp_kbmtf_14_13p6TeV_${mass}.txt" \
       > "hscp_cmb_13p6TeV_${mass}.txt"
   
   combineTool.py -M AsymptoticLimits -d "hscp_cmb_13p6TeV_${mass}.txt" -m ${mass} -n "_cmb_m${mass}" --run blind --rAbsAcc 1e-6 --rRelAcc 1e-4
   cd "${BASE_DIR}" || exit
done

# ====================================================================
# 3. COLLECT COMBINED LIMITS
# ====================================================================
cd datacards/cmb_4stubs && combineTool.py -M CollectLimits higgsCombine_cmb_4stubs_*.root --use-dirs -o limits_cmb_4stubs.json && cd "${BASE_DIR}"
cd datacards/cmb_3stubs && combineTool.py -M CollectLimits higgsCombine_cmb_3stubs_*.root --use-dirs -o limits_cmb_3stubs.json && cd "${BASE_DIR}"
cd datacards/cmb        && combineTool.py -M CollectLimits higgsCombine_cmb_m*.root       --use-dirs -o limits_cmb.json        && cd "${BASE_DIR}"

# ====================================================================
# 4. ORGANIZE PLOT FILES
# ====================================================================
rm -f limits_4stubs/*.json
rm -f limits_3stubs/*.json

#mkdir -p limits_4stubs
#mkdir -p limits_3stubs
