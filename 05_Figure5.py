import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


mpl.use("Agg")

project_root = Path(os.environ.get("OBESITY_CACHEXIA_DATA", "data"))
data_dir = project_root / "figure5"

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.45,
        "xtick.major.width": 0.4,
        "ytick.major.width": 0.4,
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
    }
)

obese_primary_order = [
    "Classic monocyte",
    "Nonclassic monocyte",
    "Resident macrophage",
    "LAM",
    "DC",
    "Neutrophil",
    "Mast",
]
short_label = {
    "Classic monocyte": "Classic mono",
    "Nonclassic monocyte": "Nonclassic mono",
    "Resident macrophage": "Resident mac",
    "Neutrophil": "Neutrophil",
    "Neutrophils": "Neutrophils",
    "Monocytes": "Monocytes",
    "Ccl+ mac": "Ccl+ mac",
    "Hsp1+ mac": "Hsp1+ mac",
    "Trem2+ mac": "Trem2+ mac",
    "Mrc1+ mac": "Mrc1+ mac",
    "LAM": "LAM",
    "DC": "DC",
    "Mast": "Mast",
    "Obesity | Classic monocyte": "Ob | Classic mono",
    "Obesity | Nonclassic monocyte": "Ob | Nonclassic mono",
    "Obesity | Resident macrophage": "Ob | Resident mac",
    "Obesity | LAM": "Ob | LAM",
    "Cachexia | Monocytes": "CAC | Monocytes",
    "Cachexia | Ccl+ mac": "CAC | Ccl+ mac",
    "Cachexia | Hsp1+ mac": "CAC | Hsp1+ mac",
    "Cachexia | Trem2+ mac": "CAC | Trem2+ mac",
    "Cachexia | Mrc1+ mac": "CAC | Mrc1+ mac",
}
obese_monomac_order = [
    "Classic_monocyte",
    "Nonclassic_monocyte",
    "Resident_macrophage",
    "LAM",
]

cachexia_primary_order = [
    "Ccl+ mac",
    "Hsp1+ mac",
    "Trem2+ mac",
    "Mrc1+ mac",
    "Monocytes",
    "Neutrophils",
]
cachexia_monomac_order = [
    "Monocytes",
    "Ccl+ mac",
    "Hsp1+ mac",
    "Trem2+ mac",
    "Mrc1+ mac",
]

label_colors = {
    "Classic monocyte": "#5E81AC",
    "Nonclassic monocyte": "#81A1C1",
    "Resident macrophage": "#A3BE8C",
    "LAM": "#D08770",
    "DC": "#B48EAD",
    "Neutrophil": "#EBCB8B",
    "Mast": "#8FBCBB",
    "Ccl+ mac": "#E64B35",
    "Hsp1+ mac": "#4DBBD5",
    "Trem2+ mac": "#00A087",
    "Mrc1+ mac": "#3C5488",
    "Monocytes": "#7E6148",
    "Neutrophils": "#8491B4",
}

score_cmap = LinearSegmentedColormap.from_list(
    "score_cmap", ["#899BB1", "#BBC4CC", "#F7F2EE", "#DBB8B2", "#BB837B"]
)
blue_cmap = LinearSegmentedColormap.from_list(
    "blue_cmap", ["#F7F2EE", "#BBC4CC", "#899BB1", "#7D97A8"]
)
green_cmap = LinearSegmentedColormap.from_list(
    "green_cmap", ["#F7F2EE", "#E1E6DD", "#95A897", "#80998A"]
)

def read_table(name):
    return pd.read_csv(data_dir / name, sep="\t")

def trim_axes(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=5.3, pad=1.2)
    ax.xaxis.label.set_size(5.8)
    ax.yaxis.label.set_size(5.8)
    ax.title.set_size(6.6)
    ax.title.set_weight("bold")

def plot_feature(ax, df, score_col, title):
    plot_df = df[np.isfinite(df[score_col])].copy()
    plot_df["score_clip"] = plot_df[score_col].clip(-1.8, 1.8)
    plot_df = plot_df.sort_values("score_clip")
    sc = ax.scatter(
        plot_df["UMAP_1"],
        plot_df["UMAP_2"],
        c=plot_df["score_clip"],
        s=0.30,
        cmap=score_cmap,
        vmin=-1.8,
        vmax=1.8,
        alpha=0.95,
        linewidths=0,
        rasterized=True,
    )
    ax.set_title(title, pad=2.5)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_aspect("equal", adjustable="datalim")
    trim_axes(ax)

    cbar = ax.figure.colorbar(sc, ax=ax, fraction=0.035, pad=0.012)
    cbar.ax.tick_params(labelsize=4.8, length=1.5, width=0.3, pad=1)
    cbar.set_label("Score z", fontsize=5.2, labelpad=1.0)

def plot_violin(ax, df, score_col, order, title):
    values = []
    kept = []
    for label in order:
        sub = df.loc[df["label_display"].astype(str) == label, score_col].dropna()
        if len(sub) > 0:
            values.append(np.clip(sub.to_numpy(), -2.6, 2.6))
            kept.append(label)
    parts = ax.violinplot(values, positions=np.arange(1, len(kept) + 1), widths=0.75,
                          showmeans=False, showmedians=False, showextrema=False)
    for body, label in zip(parts["bodies"], kept):
        body.set_facecolor(label_colors.get(label, "#999999"))
        body.set_edgecolor("#333333")
        body.set_linewidth(0.3)
        body.set_alpha(0.82)
    for i, vals in enumerate(values, start=1):
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        ax.plot([i - 0.16, i + 0.16], [med, med], color="black", lw=0.55)
        ax.plot([i, i], [q1, q3], color="black", lw=0.5)
        ax.scatter([i], [med], s=4, c="black", zorder=3)
    ax.axhline(0, color="#777777", lw=0.35, zorder=0)
    ax.set_xticks(np.arange(1, len(kept) + 1))
    ax.set_xticklabels([short_label.get(x, x) for x in kept], rotation=28,
                       ha="right", fontsize=4.9)
    ax.set_ylim(-2.6, 2.6)
    ax.set_ylabel("VISION score z")
    ax.set_title(title, pad=2.5)
    trim_axes(ax)

def plot_heatmap(ax, mat, title, cmap, vmin=0, vmax=1, cbar_label="", rotation=25):
    im = ax.imshow(mat.values, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_xticklabels([short_label.get(x.replace("_", " "), x.replace("_", " "))
                        for x in mat.columns], rotation=rotation,
                       ha="right" if rotation else "center", fontsize=5.0)
    ax.set_yticklabels(mat.index, fontsize=5.2)
    ax.set_title(title, pad=3.0, fontsize=6.8, fontweight="bold")
    ax.tick_params(length=0)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat.iloc[i, j]
            if np.isfinite(val):
                red, green, blue, _ = im.cmap(im.norm(val))
                luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
                text_color = "white" if luminance < 0.5 else "#222222"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                        fontsize=4.8, color=text_color)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cbar = plt.colorbar(im, ax=ax, fraction=0.036, pad=0.016)
    cbar.ax.tick_params(labelsize=4.8, length=1.5, width=0.3, pad=1)
    if cbar_label:
        cbar.set_label(cbar_label, fontsize=5.2, labelpad=1.0)

obesity_score = read_table("obesity_specific_scores_by_cell.tsv")
cachexia_score = read_table("cachexia_specific_scores_by_cell.tsv")
vision_obesity = read_table("vision_obesity_specific_scores_by_cell.tsv")
vision_cachexia = read_table("vision_cachexia_specific_scores_by_cell.tsv")
assignment_long = read_table("elastic_net_mapping_assignment_fraction_long.tsv")
pan_long = read_table("panmyeloid_obese_train_cachexia_test_median_similarity.tsv")
polar = read_table("M1_M2_polarization_heatmap_summary.tsv")

obesity_score = obesity_score.dropna(subset=["UMAP_1", "UMAP_2", "obesity_specific_score_z"])
cachexia_score = cachexia_score.dropna(subset=["UMAP_1", "UMAP_2", "cachexia_specific_score_z"])

assign_mat = (
    assignment_long.pivot_table(
        index="cachexia_label",
        columns="predicted_obesity_label",
        values="fraction",
        fill_value=0,
        aggfunc="sum",
    )
    .reindex(index=cachexia_monomac_order, columns=obese_monomac_order, fill_value=0)
)
pan_mat = (
    pan_long.pivot_table(
        index="test_label",
        columns="train_label",
        values="median_similarity",
        fill_value=0,
        aggfunc="mean",
    )
    .reindex(index=cachexia_monomac_order, columns=obese_monomac_order, fill_value=0)
)

polar_order = [
    "Obesity | Classic monocyte",
    "Obesity | Nonclassic monocyte",
    "Obesity | Resident macrophage",
    "Obesity | LAM",
    "Cachexia | Monocytes",
    "Cachexia | Ccl+ mac",
    "Cachexia | Hsp1+ mac",
    "Cachexia | Trem2+ mac",
    "Cachexia | Mrc1+ mac",
]
polar_mat = (
    polar.pivot_table(
        index="state_display",
        columns="polarization",
        values="mean_score_z",
        fill_value=np.nan,
        aggfunc="mean",
    )
    .reindex(index=polar_order, columns=["M1-like", "M2/suppressive"])
)

def plot_states(ax, scores, order, title):
    for state in order:
        cells = scores.loc[scores["label_display"] == state]
        ax.scatter(cells["UMAP_1"], cells["UMAP_2"], s=1.4,
                   color=label_colors[state], linewidths=0,
                   label=short_label[state], rasterized=True)
    ax.set(title=title, xlabel="UMAP_1", ylabel="UMAP_2")
    ax.legend(frameon=False, fontsize=6, markerscale=2)
    trim_axes(ax)

# Panel A. Obesity myeloid states
panel_a, ax = plt.subplots()
plot_states(ax, obesity_score, obese_primary_order, "Obesity states")
# Panel B. Obesity-specific signature on UMAP
panel_b, ax = plt.subplots()
plot_feature(ax, obesity_score, "obesity_specific_score_z", "Obesity-specific signature")

# Panel C. Obesity VISION scores by state
panel_c, ax = plt.subplots()
plot_violin(ax, vision_obesity, "vision_obesity_specific_score_z", obese_primary_order,
            "Obesity VISION")

# Panel D. Cachexia myeloid states
panel_d, ax = plt.subplots()
plot_states(ax, cachexia_score, cachexia_primary_order, "Cachexia states")
# Panel E. Cachexia-specific signature on UMAP
panel_e, ax = plt.subplots()
plot_feature(ax, cachexia_score, "cachexia_specific_score_z", "Cachexia-specific signature")

# Panel F. Cachexia VISION scores by macrophage state
panel_f, ax = plt.subplots()
plot_violin(ax, vision_cachexia, "vision_cachexia_specific_score_z", cachexia_primary_order[:4],
            "CAC VISION")

# Panel G. Obesity-trained cell-state assignment
panel_g, ax = plt.subplots()
plot_heatmap(ax, assign_mat, "Obesity-trained assignment", blue_cmap, cbar_label="Fraction")
# Panel H. Median similarity across repeated runs
panel_h, ax = plt.subplots()
plot_heatmap(ax, pan_mat, "Repeated cross-state similarity", green_cmap, cbar_label="Median")

# Panel I. Macrophage polarization programs
panel_i, ax = plt.subplots()
plot_heatmap(ax, polar_mat, "Macrophage polarization programs", score_cmap,
             vmin=-1.6, vmax=1.6, cbar_label="Mean score z", rotation=0)

if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("Supply at most one output directory.")
    output = Path(sys.argv[1] if len(sys.argv) == 2 else "figures") / "figure5"
    output.mkdir(parents=True, exist_ok=True)
    panels = (panel_a, panel_b, panel_c, panel_d, panel_e, panel_f, panel_g, panel_h, panel_i)
    for name, figure in zip("ABCDEFGHI", panels):
        figure.savefig(output / f"panel_{name}.pdf", bbox_inches="tight")
        plt.close(figure)
