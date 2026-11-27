#!/usr/bin/env python3
"""Print a LaTeX table: data yield and signal fraction (%) per category.

   python3 make_category_table.py
   python3 make_category_table.py --columns data_obs HSCP_1000 HSCP_3000 HSCP_6000
"""
import argparse
import uproot

# Rows: folder index -> label, in the order they appear in the table.
# Rename, reorder or comment out rows as you like.
ROW_NAMES = {
    1:  r"\texttt{stub4\_bx124}",
    2:  r"\texttt{stub4\_bx123}",
    3:  r"\texttt{stub4\_bx1234}",
    4:  r"\texttt{stub4\_bx1222\_2tracks}",
    5:  r"\texttt{stub4\_bx1122\_2tracks}",
    6:  r"\texttt{stub4\_bx1112\_2tracks}",
    7:  r"\texttt{stub3\_bx124\_slow}",
    8:  r"\texttt{stub3\_bx124\_fast}",
    9:  r"\texttt{stub3\_bx123\_slow}",
    10: r"\texttt{stub3\_bx123\_fast}",
    11: r"\texttt{stub3\_bx122\_slow\_2tracks}",
    12: r"\texttt{stub3\_bx122\_fast\_2tracks}",
    13: r"\texttt{stub3\_bx112\_slow\_2tracks}",
    14: r"\texttt{stub3\_bx112\_fast\_2tracks}",
}

# Column headers: histogram name -> label. Anything missing uses the histogram name.
COL_NAMES = {
    "data_obs": "Data",
    "HSCP_1000": r"\SI{1}{\tera\electronvolt}",
    #"HSCP_2000": r"\SI{2}{\tera\electronvolt}",
    "HSCP_3000": r"\SI{3}{\tera\electronvolt}",
    #"HSCP_4000": r"\SI{4}{\tera\electronvolt}",
    #"HSCP_5000": r"\SI{5}{\tera\electronvolt}",
    "HSCP_6000": r"\SI{6}{\tera\electronvolt}",
}

ALL_COLUMNS = ["data_obs"] + [f"HSCP_{m}" for m in range(1000, 6001, 500)]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--file", default="/eos/user/f/flarover/HSCP_2025/COMBINE/CMSSW_15_0_10/src/CombineHarvester/imprKBMTF_Datacard/hscp_kbmtf.input.root")
    p.add_argument("--columns", nargs="+", default=COL_NAMES,
                   help="histograms to show, e.g. data_obs HSCP_1000 HSCP_6000")
    p.add_argument("--flow", action="store_true", help="include under/overflow bins")
    args = p.parse_args()

    f = uproot.open(args.file)

    # yields[col][row]
    yields = {col: {} for col in args.columns}
    for idx in ROW_NAMES:
        d = f[f"hscp_kbmtf_{idx}_13p6TeV"]
        for col in args.columns:
            yields[col][idx] = d[col].values(flow=args.flow).sum()

    # signal: fraction of its total over the categories in the table
    totals = {col: sum(yields[col].values()) for col in args.columns}

    header = " & ".join(["Category"] + [COL_NAMES.get(c, c.replace("_", r"\_")) for c in args.columns])
    lines = [r"\begin{tabular}{l" + "r" * len(args.columns) + "}",
             r"\toprule",
             header + r" \\",
             r"\midrule"]
    for idx, label in ROW_NAMES.items():
        cells = [label]
        for col in args.columns:
            y = yields[col][idx]
            if col == "data_obs":
                cells.append(f"{y:.0f}")
            else:
                cells.append(f"{100 * y / totals[col]:.1f}")
        lines.append(" & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]

    print("\n".join(lines))


if __name__ == "__main__":
    main()