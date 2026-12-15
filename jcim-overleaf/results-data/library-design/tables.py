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
    t2 = pd.read_csv(data / "table-2.csv").set_index("policy")
    body = []
    for key, name, attempts in [
        ("uniform", "Uniform", "1,000"),
        ("even", "Nearly even", "470 or 480"),
        ("tiered", "By flexibility", "10 to 1,000"),
        ("production", "Production quotas", "11 to 1,100"),
    ]:
        x = t2.loc[key]
        shade = r"\cellcolor[HTML]{E2F1EE}" if key in ["even", "tiered"] else ""
        rate = f"{x.hits_075:.2f}"
        if shade:
            rate = r"\textbf{" + rate + "}"
        body.append(
            shade
            + row(
                [
                    name,
                    attempts,
                    "10:1" if key == "production" else "90:10",
                    f"{int(x.attempts):,}",
                    f"{x.hits_050:.2f}",
                    rate,
                ]
            )
        )
    table(
        "table-2",
        "sampling-schedules",
        "Expected recovery under four sampling schedules on 1,044 PDBbind ref entries.",
        [
            "Schedule",
            r"Attempts\\per ligand",
            r"Qwen/LoQI\\ratio",
            r"Total\\attempts",
            r"Hit at 0.5~\AA{}\\(\%)",
            r"Hit at 0.75~\AA{}\\(\%)",
        ],
        body,
        r"""Shaded schedules use the same number of attempts from each generator. The nearly even schedule averages over random assignment of 480 attempts to 555 ligands and 470 to the rest. For 0--2, 3, 4 and $\geq$5 strict rotatable bonds, the respective quotas are 10, 90, 700 and 1,000 by flexibility, and 11, 110, 880 and 1,100 in production. Estimates use the benchmark pools throughout. Rejected or unfilled slots count as misses. The same panel informed the schedule and its evaluation.""",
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
    matched = pd.read_csv(data / "support-matched.csv")
    fixed = pd.read_csv(data / "support-fixed.csv")
    for co, title in [("core", "CASF core (94 entries)"), ("ref", "PDBbind ref (1,044 entries)")]:
        body = []
        m = matched.query("cohort==@co").set_index("method")
        f = fixed.query("cohort==@co").set_index("method")
        for i, name in enumerate(t.method.tolist() + ["ChEMBL3D-PB"]):
            if i == 10:
                body.append(r"\midrule")
            x = m.loc[name]
            a = [
                str(int(x.n_defined)),
                f"{x.clusters_0p5:.1f}",
                f"{x.distance:.3f}",
                f"{x.recovery_0p75:.1f}",
            ]
            if name in f.index:
                y = f.loc[name]
                b = [str(int(y.n_defined)), f"{y.clusters:.1f}", f"{y.distance:.3f}", f"{y.recovery:.1f}"]
            else:
                b = ["---"] * 4
            body.append(color(i) + row([method(i, name)] + a + b))
        table(
            "support-" + co,
            "comparison-" + co,
            "Recovery and diversity at two candidate targets on " + title + ".",
            ["Generator"] + [r"$n$", r"Clusters", r"RMSD", r"Hit (\%)"] * 2,
            body,
            r"""The matched target uses each entry's stored ChEMBL3D count before filtering. The fixed target uses up to 1,000 candidates. Clusters and best RMSD (\AA{}) average over the $n$ measurable entries following PoseBusters filtering. Clusters use 0.5~\AA{}. Hit gives the percentage of all entries recovered within 0.75~\AA{}, including empty ensembles as misses. The stored baseline has no fixed-target row.""",
            r"""& \multicolumn{4}{c}{\textbf{Matched ChEMBL3D count}} & \multicolumn{4}{c}{\textbf{1,000 candidates}} \\
\cmidrule(lr){2-5}\cmidrule(lr){6-9}""",
            size="footnotesize",
        )
    body = []
    for i, name in enumerate(t.method.tolist() + ["ChEMBL3D-PB"]):
        if i == 10:
            body.append(r"\midrule")
        cells = [method(i, name)]
        for co in ["core", "ref"]:
            x = matched.query("method==@name and cohort==@co").iloc[0]
            cells.extend([f"{x.clusters_1p0:.1f}", f"{x.largest_percent:.1f}", f"{x.recovery_0p5:.1f}"])
        body.append(color(i) + row(cells))
    table(
        "support-thresholds",
        "single-reference-sensitivity",
        "Alternative radii at matched ChEMBL3D counts.",
        ["Generator"] + [r"Clusters", r"Largest (\%)", r"Hit (\%)"] * 2,
        body,
        r"""Cluster counts and the fraction of conformers in the largest cluster use a 1.0~\AA{} radius. Hit uses a 0.5~\AA{} recovery cutoff. The baseline uses the stored ensembles after PoseBusters filtering.""",
        r"""& \multicolumn{3}{c}{\textbf{CASF core}} & \multicolumn{3}{c}{\textbf{PDBbind ref}} \\
\cmidrule(lr){2-4}\cmidrule(lr){5-7}""",
        size="footnotesize",
    )
