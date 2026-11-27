#!/bin/bash
cd "${CMSSW_BASE}/src/CombineHarvester/outputDatacard/limits_lxbatch" || exit

mkdir -p limits_4stubs limits_3stubs limits_cmb

# Rename and move files based on your original logic
cp limits_kbmtf_1.json limits_4stubs/stub4_bx124.json
cp limits_kbmtf_2.json limits_4stubs/stub4_bx123.json
cp limits_kbmtf_3.json limits_4stubs/stub4_bx1234.json
cp limits_kbmtf_4.json limits_4stubs/stub4_bx1222.json
cp limits_kbmtf_5.json limits_4stubs/stub4_bx1122.json
cp limits_kbmtf_6.json limits_4stubs/stub4_bx1112.json

cp limits_kbmtf_7.json limits_3stubs/stub3_bx124_slow.json
cp limits_kbmtf_8.json limits_3stubs/stub3_bx124_fast.json
cp limits_kbmtf_9.json limits_3stubs/stub3_bx123_slow.json
cp limits_kbmtf_10.json limits_3stubs/stub3_bx123_fast.json
cp limits_kbmtf_11.json limits_3stubs/stub3_bx122_slow.json
cp limits_kbmtf_12.json limits_3stubs/stub3_bx122_fast.json
cp limits_kbmtf_13.json limits_3stubs/stub3_bx112_slow.json
cp limits_kbmtf_14.json limits_3stubs/stub3_bx112_fast.json

cp limits_cmb_4stubs.json limits_cmb/stub4.json
cp limits_cmb_3stubs.json limits_cmb/stub3.json
cp limits_cmb_4stubs.json limits_4stubs/stub4.json
cp limits_cmb_3stubs.json limits_3stubs/stub3.json
cp limits_cmb.json limits_cmb/.

# Plot the total combination
plotLimits.py limits_cmb.json --show exp --output limit_cmb --logy --limit-on "#sigma (pb)" --x-title "m_{HSCP} (GeV)"

echo "Plotting complete!"