#!/usr/bin/env python3
"""Calibrated digitisation of Varum et al. 2011 (PLoS ONE) Figure 3D.

Source image: PMC3117868.1/pone.0020914.g003.jpg (611 x 780 px), obtained from
the PMC cloud archive. No numerical OCR/ATP values exist in the paper's text or
supplementary files (S2/S3 contain qPCR p-values and Ct values), so the figure
pixels are the only numerical source.

Method
------
1. Axis tick labels were read by tesseract OCR on 4x/6x upscaled crops. For
   the top-right bar panel the tokens were 1.4, 1.2, 0.8, 0.6, 0.4, 0.2 at
   pixel rows 218, 239, 282, 303, 324, 345 (1x coordinates).
   Linear calibration: value(y) = 3.457 - 0.00945 y  (r = 1.0 by construction).
2. Bars are located as columns with a long ink run inside the panel, and the
   bar top is the highest row with ink across >= 60 % of the bar width (this
   excludes thin error bars).
3. Panel identity: the digitised ordering H7TF > AE iPS > WA01 ~ IMR-90 is
   exactly the ordering stated in the published Results ("the lowest basal OCR
   was observed for hESCs (WA01) and the differentiated line IMR-90 ... AE IPSC
   displayed intermediate basal OCR levels between H7TF and WA01"). We
   therefore assign this panel to basal (ATP-linked) OCR.
4. The unit label of this panel could not be OCR'd; the Methods state that
   normalised OCR is expressed in pmol O2/min/ug protein. Values are reported
   as axis units and converted below under that assumption.

Outputs
-------
results/varum2011_digitised.tsv
results/energy_comparison.tsv
"""
import os
import sys

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

IMG = os.path.join(L.CACHE, "energy_figures", "pone.0020914.g003.jpg")
CAL = [(1.4, 218), (1.2, 239), (0.8, 282), (0.6, 303), (0.4, 324), (0.2, 345)]
CATS = ["WA01", "AEIPS", "H7TF", "IMR-90"]
PANEL_Y = (225, 365)
PANEL_X = (310, 611)


def calibrate():
    vals = np.array([c[0] for c in CAL]); ys = np.array([c[1] for c in CAL])
    b, a = np.polyfit(ys, vals, 1)
    return a, b


def detect_bars():
    im = np.asarray(Image.open(IMG).convert("RGB")).astype(int)
    ink = (255 - im.min(axis=2)) > 45
    y0, y1 = PANEL_Y; x0, x1 = PANEL_X
    sub = ink[y0:y1, x0:x1]
    cols = sub.sum(0)
    cand = cols >= 12
    groups, s = [], None
    for i, v in enumerate(cand):
        if v and s is None:
            s = i
        if not v and s is not None:
            if i - s >= 8:
                groups.append((s, i - 1))
            s = None
    out = []
    for a, b in groups:
        block = sub[:, a:b + 1]
        frac = block.sum(1) / (b - a + 1)
        rows = np.flatnonzero(frac >= 0.6)
        top_rel = int(rows.min()) if len(rows) else None
        top = y0 + top_rel if top_rel is not None else None
        # thin error-bar extent: any ink above the bar top within the bar span
        upper = top
        if top_rel is not None:
            for yy in range(top_rel - 1, max(top_rel - 40, 0), -1):
                if frac[yy] > 0.02:
                    upper = y0 + yy
                elif frac[yy] == 0:
                    break
        out.append({"x0": x0 + a, "x1": x0 + b, "x_center": x0 + (a + b) / 2,
                    "bar_top_px": top, "upper_px": upper})
    # keep the four widest bars (the axis tick marks are narrow)
    df = pd.DataFrame(out)
    df["width"] = df.x1 - df.x0
    df = df[df.width >= 15].sort_values("x_center").reset_index(drop=True)
    return df


def main():
    a, b = calibrate()
    bars = detect_bars()
    assert len(bars) == 4, bars
    bars["category"] = CATS
    bars["basal_ocr_axis_units"] = a + b * bars.bar_top_px
    bars["upper_axis_units"] = a + b * bars.upper_px
    bars["sem_axis_units"] = bars.upper_axis_units - bars.basal_ocr_axis_units
    bars["panel"] = "basal_OCR(D)"
    bars[["panel", "category", "x_center", "bar_top_px", "basal_ocr_axis_units",
          "upper_axis_units", "sem_axis_units"]].to_csv(
        os.path.join(L.RESULTS, "varum2011_digitised.tsv"), sep="\t", index=False)
    print(bars[["category", "x_center", "bar_top_px", "basal_ocr_axis_units",
                "sem_axis_units"]].round(3).to_string(index=False))

    # ---- derived ATP production and comparison with our turnover estimate ----
    summ = pd.read_csv(os.path.join(L.RESULTS, "energetics_summary.tsv"), sep="\t").set_index("state")
    rows = []
    atp_per_o2 = 5.0  # P/O 2.5 per O atom
    for _, r in bars.iterrows():
        for prot_pg in [100, 200, 400]:
            ocr = r.basal_ocr_axis_units  # pmol O2/min/ug protein
            # pmol O2/min/ug * pg/cell = 1e-12 mol/1e6 * ... convert directly:
            # 1 pmol = 1e-12 mol; 1 ug = 1e6 pg
            o2_mol_per_min_cell = ocr * 1e-12 * prot_pg / 1e6
            atp_per_h = o2_mol_per_min_cell * 60 * atp_per_o2 * L.AVOGADRO
            rows.append({"category": r.category, "protein_pg_per_cell": prot_pg,
                         "basal_ocr": ocr, "atp_per_cell_h": atp_per_h})
    cmp = pd.DataFrame(rows)
    hp = cmp[cmp.category == "WA01"].set_index("protein_pg_per_cell").atp_per_cell_h
    for prot, val in hp.items():
        cmp.loc[len(cmp)] = {"category": "mRNA_turnover_hPSC", "protein_pg_per_cell": prot,
                             "basal_ocr": np.nan,
                             "atp_per_cell_h": summ.loc["hPSC", "total_atp_per_cell_h"]}
        cmp.loc[len(cmp)] = {"category": "mRNA_turnover_endoderm", "protein_pg_per_cell": prot,
                             "basal_ocr": np.nan,
                             "atp_per_cell_h": summ.loc["endoderm", "total_atp_per_cell_h"]}
    cmp["fraction_of_mito_atp"] = np.nan
    for prot in [100, 200, 400]:
        mito = hp[prot]
        for cat in ["mRNA_turnover_hPSC", "mRNA_turnover_endoderm"]:
            m = (cmp.category == cat) & (cmp.protein_pg_per_cell == prot)
            cmp.loc[m, "fraction_of_mito_atp"] = cmp.loc[m, "atp_per_cell_h"] / mito
    cmp.to_csv(os.path.join(L.RESULTS, "energy_comparison.tsv"), sep="\t", index=False)
    print("\ncomparison (ATP per cell per hour):")
    print(cmp.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
