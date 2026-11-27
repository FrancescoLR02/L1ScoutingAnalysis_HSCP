cd "${CMSSW_BASE}/src/CombineHarvester/VR_outputDatacard" || exit

#echo "* autoMCStats 0.0" | tee -a  hscp_kbmtf_*.txt



# combine -M GoodnessOfFit hscp_kbmtf_1_13p6TeV_3000.txt --algo=saturated -m 3000 
# combine -M GoodnessOfFit hscp_kbmtf_1_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/1_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx124"
# # cp gof_plot.png gof_stub4_bx124.png



# combine -M GoodnessOfFit hscp_kbmtf_2_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_2_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/2_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx123"
# # cp gof_plot.png gof_stub4_bx123.png



# combine -M GoodnessOfFit hscp_kbmtf_3_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_3_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/3_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx1234"
# # cp gof_plot.png gof_stub4_bx1234.png
# #

# combine -M GoodnessOfFit hscp_kbmtf_4_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_4_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/4_gof.json
# #plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx1222, 2 tracks"
# #cp gof_plot.png gof_stub4_bx1222.png


# #
# combine -M GoodnessOfFit hscp_kbmtf_5_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_5_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o gof.json
# plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx1122, 2 tracks"
# cp gof_plot.png gof_stub4_bx1122.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_6_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_6_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/6_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub4_bx1112, 2 tracks"
# # cp gof_plot.png gof_stub4_bx1112.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_7_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_7_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/7_gof.json
# #plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx124_slow"
# #cp gof_plot.png gof_stub3_bx124_slow.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_8_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_8_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/8_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx124_fast"
# # cp gof_plot.png gof_stub3_bx124_fast.png
# #

# combine -M GoodnessOfFit hscp_kbmtf_9_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_9_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/9_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx123_slow"
# # cp gof_plot.png gof_stub3_bx123_slow.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_10_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_10_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/10_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx123_fast"
# # cp gof_plot.png gof_stub3_bx123_fast.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_11_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_11_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/11_gof.json
# #plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx122_slow, 2 tracks"
# #cp gof_plot.png gof_stub3_bx122_slow.png
# # #
# combine -M GoodnessOfFit hscp_kbmtf_12_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_12_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/12_gof.json
# # #plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx122_fast, 2 tracks"
# # #cp gof_plot.png gof_stub3_bx122_fast.png
# # #
# combine -M GoodnessOfFit hscp_kbmtf_13_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_13_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/13_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx112_slow, 2 tracks"
# # cp gof_plot.png gof_stub3_bx112_slow.png
# #
# combine -M GoodnessOfFit hscp_kbmtf_14_13p6TeV_3000.txt --algo=saturated -m 3000
# combine -M GoodnessOfFit hscp_kbmtf_14_13p6TeV_3000.txt --algo=saturated -t 200 -m 3000
# combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o GoF_10/14_gof.json
# # plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="stub3_bx112_fast, 2 tracks"
# # cp gof_plot.png gof_stub3_bx112_fast.png



combineCards.py hscp_kbmtf_1_13p6TeV_3000.txt hscp_kbmtf_2_13p6TeV_3000.txt hscp_kbmtf_3_13p6TeV_3000.txt hscp_kbmtf_5_13p6TeV_3000.txt hscp_kbmtf_6_13p6TeV_3000.txt hscp_kbmtf_8_13p6TeV_3000.txt hscp_kbmtf_10_13p6TeV_3000.txt hscp_kbmtf_11_13p6TeV_3000.txt hscp_kbmtf_12_13p6TeV_3000.txt hscp_kbmtf_13_13p6TeV_3000.txt > modeldependent_combined.txt
combine -M GoodnessOfFit modeldependent_combined.txt --algo=saturated -m 3000
combine -M GoodnessOfFit modeldependent_combined.txt --algo=saturated -t 1000 -m 3000
combineTool.py -M CollectGoodnessOfFit --input higgsCombineTest.GoodnessOfFit.mH3000.root higgsCombineTest.GoodnessOfFit.mH3000.123456.root -o gof.json
plotGof.py gof.json --statistic saturated -o gof_plot --mass=3000.0 --title-right="Combined (model-dependent)"
cp gof_plot.png gof_modeldependent_cmb.png

