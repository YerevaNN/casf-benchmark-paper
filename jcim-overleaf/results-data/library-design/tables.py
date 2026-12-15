"""Build editable tables for the manuscript, with complete notes."""

from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[2]
data = Path(__file__).resolve().parent / "data"


def row(cells):
    return " & ".join(cells) + r" \\"


def head(labels):
    return row([r"\shortstack{" + label + "}" for label in labels])


def table(name, label, title, labels, body, note, group="", size="small"):
    prefix = (
        r"""\begin{table*}[!htbp]
\centering
\caption{"""
        + title
        + r"""}
\label{tab:"""
        + label
        + r"""}
\par\smallskip
\sffamily """
        + chr(92)
        + size
        + r"""
\setlength{\tabcolsep}{2.3pt}
\renewcommand{\arraystretch}{1.28}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l"""
        + "r" * (len(labels) - 1)
        + r"""@{}}
\toprule
"""
    )
    result = (
        prefix
        + group
        + "\n"
        + head(labels)
        + r"""
\midrule
"""
        + "\n".join(body)
        + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize\raggedright
"""
        + note
        + r"""
\end{minipage}
\end{table*}
"""
    )
    (root / "tables" / (name + ".tex")).write_text(result)


def color(i):
    if i == 8:
        return r"\cellcolor[HTML]{E3F1FA}"
    if i == 9:
        return r"\cellcolor[HTML]{FEEFE3}"
    return ""


def method(i, name):
    return r"\textbf{" + name + "}" if i in (8, 9) else name


if __name__ == "__main__":
    t = pd.read_csv(data / "table-1.csv")

    body = []
    for i, x in t.iterrows():
        if i in [4, 8]:
            body.append(r"\midrule")
        pb = r"$>99.9$" if 99.95 <= x.pooled_pb_pct < 100 else f"{x.pooled_pb_pct:.1f}"
        body.append(
            color(i)
            + row(
                [
                    method(i, x.method),
                    f"{x.mean_clusters_050:.1f}",
                    f"{x.coverage_pct:.1f}",
                    f"{x.precision_pct:.1f}",
                    f"{x.mat_r:.3f}",
                    pb,
                    f"{x.median_energy_sd:,.1f}" + (r"$^{*}$" if x.energy_n < 22 else ""),
                ]
            )
        )
    table(
        "table-1",
        "plinder-ensembles",
        "Geometric diversity, experimental agreement and quality across 22 PLINDER ligands.",
        [
            "Generator",
            r"Clusters\\0.5~\AA{}",
            r"Coverage\\(\%)",
            r"Precision\\(\%)",
            r"MAT-R\\(\AA{})",
            r"PB pass\\(\%)",
            r"Energy SD\\(kcal/mol)",
        ],
        body,
        r"""Coverage is the percentage of experimental conformations with a generated match. Precision is the percentage of generated conformers with an experimental match. Both use an aligned heavy-atom RMSD $\leq 0.75$~\AA{}. MAT-R averages the distance from each reference to its nearest generated conformer. These metrics and cluster counts weight ligands equally. The PoseBusters (PB) pass rate pools conformers. Energy SD is the median within-ligand standard deviation of MMFF94s energies among passing conformers. $^{*}$FlowR has energy measurements for 21 ligands.""",
        r"""& \multicolumn{4}{c}{\textbf{Full supplied ensembles}} & \multicolumn{1}{c}{\textbf{All}} & \multicolumn{1}{c}{\textbf{Passing}} \\
\cmidrule(lr){2-5}\cmidrule(lr){6-6}\cmidrule(lr){7-7}""",
    )
    # Keep Table 1's generator order. The stored ensemble has only one target.
    targets = pd.read_csv(root / "results-data/three-dataset-tables/table3.csv")
    recovery = targets.pivot(index="method", columns=["cohort", "budget"], values="recovery")
    body = []
    for i, name in enumerate([*t.method, "ChEMBL3D-PB"]):
        if i in [4, 8, 10]:
            body.append(r"\midrule")
        cells = [name]
        for cohort in ["core", "ref"]:
            matched = recovery.loc[name, (cohort, "chembl_count")]
            fixed = recovery.loc[name, (cohort, "fixed")]
            cells.append(f"{matched:.1f}")
            if name == "ChEMBL3D-PB":
                cells.extend(["---", "---"])
            else:
                cells.append(f"{fixed:.1f}")
                gain = f"{fixed - matched:+.1f}"
                cells.append(r"\cellcolor[HTML]{EFF7F5}\textcolor[HTML]{00675F}{\textbf{" + gain + "}}")
        body.append(row(cells))
    table(
        "recovery",
        "recovery",
        r"Recovery (\%) of bound conformations within 0.75~\AA{} at two candidate targets.",
        ["Generator"] + ["ChEMBL count", "1,000", "Gain (pp)"] * 2,
        body,
        r"""Both targets count candidates before PoseBusters filtering. The ChEMBL count is the number of conformers stored for each stereoisomer. Gains are differences in percentage points (pp) calculated from unrounded recovery rates. ChEMBL3D-PB is the filtered stored ensemble.""",
        r"""& \multicolumn{3}{c}{\textbf{CASF core (94)}} & \multicolumn{3}{c}{\textbf{PDBbind ref (1,044)}} \\
\cmidrule(lr){2-4}\cmidrule(lr){5-7}""",
    )
    t3 = pd.read_csv(data / "table-3.csv", index_col=0)
    body = []
    for i, (label, x) in enumerate(t3.iterrows()):
        if i == 3:
            body.append(r"\midrule")
        shade = r"\cellcolor[HTML]{E2F1EE}" if i in [2, 3] else ""
        cells = [f"{v:,}" for v in x]
        if shade:
            cells[-1] = r"\textbf{" + cells[-1] + "}"
        body.append(shade + row([label] + cells))
        if i == 2:
            body.append(row([r"Pass rate among saved (\%)"] + [f"{v:.2f}" for v in 100 * x / t3.iloc[1]]))
        elif i == 4:
            coverage = 100 * t3.iloc[3] / (t3.iloc[3] + x)
            body.append(row([r"Structures with a pass (\%)"] + [f"{v:.2f}" for v in coverage]))
    table(
        "table-3",
        "library-accounting",
        "Generation and structural validation for 1,763,929 ChEMBL34 structures.",
        ["Measure", "Qwen", "LoQI", "Combined"],
        body,
        r"""Geometry counts include repeats. Passing geometries satisfy all 16 structural checks, which exclude the energy-ratio test. The last three rows use distinct structure identifiers after joining the generator records. A single passing conformer from either generator suffices for the combined count. Qwen received ten attempts per LoQI attempt.""",
    )
    body = []
    for i, x in t.iterrows():
        body.append(
            color(i)
            + row(
                [
                    method(i, x.method),
                    f"{x.supplied:,}",
                    f"{x.pb_pass:,}",
                    f"{x.clusters_100:.1f}",
                    f"{x.largest_100_pct:.1f}",
                    f"{x.coverage_050_pct:.1f}",
                    f"{x.precision_050_pct:.1f}",
                    f"{x.mat_p:.3f}",
                ]
            )
        )
    table(
        "support-plinder",
        "plinder-secondary",
        "Additional PLINDER thresholds, pool sizes and matching distances.",
        [
            "Generator",
            "Supplied",
            r"PB\\passing",
            r"Clusters\\1.0~\AA{}",
            r"Largest\\(\%)",
            r"Coverage\\(\%)",
            r"Precision\\(\%)",
            r"MAT-P\\(\AA{})",
        ],
        body,
        r"""The two count columns pool all conformers. Other columns average the full supplied ensembles with equal weight per ligand. Largest gives the fraction in the largest 1.0~\AA{} cluster. Coverage and precision here use the stricter 0.5~\AA{} cutoff. MAT-P averages the distance from each generated conformer to the nearest experimental reference.""",
        size="footnotesize",
    )
