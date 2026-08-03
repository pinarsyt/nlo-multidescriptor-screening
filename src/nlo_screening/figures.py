# SPDX-License-Identifier: GPL-3.0-only
"""Figure generation for the descriptor and response analyses.

Figure widths are set to their final placement width so that type is rendered at
printed size and needs no rescaling afterwards.
"""
from __future__ import annotations

from pathlib import Path
from typing import Final

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kruskal, spearmanr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from .labeling import label_points

FAMILY_ORDER: Final = ["Ar-substituted", "R-substituted", "π-bridge"]
COLORS: Final = {fam: f"C{i}" for i, fam in enumerate(FAMILY_ORDER)}

# Physical sizes (inches) of each figure at its final placement width.
# Drawing at the target size keeps the point size of all text intact.
FIGURE_SIZES: Final[dict[str, tuple[float, float]]] = {
    "main_geometry_map": (3.20, 2.32),
    "main_extension_alpha": (3.46, 2.52),
    "main_extension_gap": (3.38, 2.48),
    "dynamic_static_vs_1064": (3.12, 2.28),
    "main_correlation_heatmap": (3.46, 2.91),
    "main_family_boxplot": (3.46, 2.50),
    "main_mu_beta": (6.45, 4.03),
    "main_gap_beta": (3.28, 2.43),
    "dynamic_532_to_1064_ratios": (6.15, 4.32),
    "si_pca": (6.35, 4.61),
    "si_plane_rmsd_beta": (6.35, 4.74),
    "si_thickness_mu": (6.45, 4.00),
}

SINGLE_COLUMN_WIDTH: Final = 3.6
MARKER_SIZE_SINGLE: Final = 29
MARKER_SIZE_WIDE: Final = 38


def _is_single(width: float) -> bool:
    return width <= SINGLE_COLUMN_WIDTH


def _font_profile(width: float) -> dict[str, float]:
    """Return font sizes in points for the final physical plot width."""
    if _is_single(width):
        return {
            "title": 8.3,
            "axis": 8.2,
            "tick": 7.4,
            "legend": 6.7,
            "point": 7.0,
            "heat": 7.1,
        }
    return {
        "title": 10.5,
        "axis": 9.8,
        "tick": 8.8,
        "legend": 8.1,
        "point": 7.8,
        "heat": 8.4,
    }


def _new_figure(stem: str, *, panels: int = 1, width_ratios=None):
    width, height = FIGURE_SIZES[stem]
    if panels == 1:
        fig, ax = plt.subplots(figsize=(width, height))
        return fig, ax, width
    fig, axes = plt.subplots(
        1,
        panels,
        figsize=(width, height),
        gridspec_kw={"width_ratios": width_ratios} if width_ratios else None,
    )
    return fig, axes, width


def _style(ax, fonts: dict[str, float]) -> None:
    ax.grid(True, alpha=0.18, linewidth=0.45)
    ax.tick_params(labelsize=fonts["tick"], width=0.65, length=2.8, pad=2.0)
    for spine in ax.spines.values():
        spine.set_linewidth(0.65)


def _scatter(ax, df: pd.DataFrame, x: str, y: str, fonts: dict[str, float], width: float, legend: bool = True) -> None:
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    for fam in FAMILY_ORDER:
        sub = df[df["Family"] == fam]
        ax.scatter(
            sub[x],
            sub[y],
            s=marker_size,
            color=COLORS[fam],
            edgecolor="white",
            linewidth=0.42,
            alpha=0.96,
            label=fam,
            zorder=3,
        )
    if legend:
        ax.legend(
            fontsize=fonts["legend"],
            markerscale=0.78,
            frameon=True,
            borderpad=0.28,
            handletextpad=0.35,
            labelspacing=0.22,
            borderaxespad=0.35,
        )


def _set_labels(ax, xlabel: str, ylabel: str, fonts: dict[str, float]) -> None:
    ax.set_xlabel(xlabel, fontsize=fonts["axis"], labelpad=2.5)
    ax.set_ylabel(ylabel, fontsize=fonts["axis"], labelpad=2.5)


def _save(fig, out: Path, stem: str) -> Path:
    """Save a 600 dpi PNG/TIFF plus editable PDF/SVG versions."""
    out.mkdir(parents=True, exist_ok=True)
    png_path = out / f"{stem}.png"
    tiff_dir = out / "tiff_600dpi"
    pdf_dir = out / "pdf_vector"
    svg_dir = out / "svg_vector"
    for directory in (tiff_dir, pdf_dir, svg_dir):
        directory.mkdir(parents=True, exist_ok=True)

    # Do not use bbox_inches="tight" here: the exact physical dimensions set in
    # FIGURE_SIZES are intentional and must survive the write.
    common = dict(facecolor="white")
    fig.savefig(png_path, dpi=600, **common)
    fig.savefig(tiff_dir / f"{stem}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"}, **common)
    fig.savefig(pdf_dir / f"{stem}.pdf", **common)
    fig.savefig(svg_dir / f"{stem}.svg", **common)
    plt.close(fig)
    return png_path


def _point_labels(ax, data: pd.DataFrame, x: str, y: str, fonts: dict[str, float], width: float, **kwargs):
    max_radius = kwargs.pop("max_radius_pt", 60 if _is_single(width) else 85)
    return label_points(
        ax,
        data,
        x,
        y,
        fontsize=fonts["point"],
        max_radius_pt=max_radius,
        **kwargs,
    )


def generate_all_figures(df: pd.DataFrame, outdir: str | Path) -> list[Path]:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.0,
            "axes.unicode_minus": True,
            "savefig.transparent": False,
        }
    )

    # Figure 2: geometry map.
    stem = "main_geometry_map"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, df, "max_distance_A", "plane_RMSD_A", fonts, width)
    ax.set_yscale("log")
    _set_labels(ax, "Maximum heavy-atom distance (Å)", "Global plane RMSD (Å; log)", fonts)
    _style(ax, fonts)
    _point_labels(ax, df, "max_distance_A", "plane_RMSD_A", fonts, width)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Single-panel correlation figures.
    specifications = [
        (
            "main_extension_alpha",
            "max_distance_A",
            "alpha_iso_au",
            "Maximum heavy-atom distance (Å)",
            "Mean polarizability, αiso (a.u.)",
            False,
        ),
        (
            "main_extension_gap",
            "max_distance_A",
            "Eg_eV",
            "Maximum heavy-atom distance (Å)",
            "HOMO–LUMO gap, Eg (eV)",
            False,
        ),
        (
            "main_gap_beta",
            "Eg_eV",
            "log10_beta_static",
            "HOMO–LUMO gap, Eg (eV)",
            "log10(βtot / a.u.)",
            False,
        ),
        (
            "si_plane_rmsd_beta",
            "plane_RMSD_A",
            "log10_beta_static",
            "Global plane RMSD (Å; log)",
            "log10(βtot / a.u.)",
            True,
        ),
    ]
    for stem, x, y, xlabel, ylabel, log_x in specifications:
        fig, ax, width = _new_figure(stem)
        fonts = _font_profile(width)
        _scatter(ax, df, x, y, fonts, width)
        if log_x:
            ax.set_xscale("log")
        rho, p_value = spearmanr(df[x], df[y])
        ax.set_title(f"ρ = {rho:.3f}; p = {p_value:.2e}", fontsize=fonts["title"], pad=3.0)
        _set_labels(ax, xlabel, ylabel, fonts)
        _style(ax, fonts)
        _point_labels(ax, df, x, y, fonts, width)
        fig.tight_layout(pad=0.38)
        paths.append(_save(fig, out, stem))

    # Figure 7: family box plot with equal-size individual points.
    stem = "main_family_boxplot"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    groups = [df.loc[df.Family == fam, "log10_beta_static"].to_numpy() for fam in FAMILY_ORDER]
    _, p_value = kruskal(*groups)
    ax.boxplot(
        groups,
        positions=np.arange(3),
        widths=0.53,
        showfliers=False,
        boxprops={"linewidth": 0.75},
        whiskerprops={"linewidth": 0.75},
        capprops={"linewidth": 0.75},
        medianprops={"linewidth": 0.9},
    )
    plotdf = df.copy()
    plotdf["x_family"] = plotdf["Family"].map({fam: i for i, fam in enumerate(FAMILY_ORDER)}).astype(float)
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    for fam in FAMILY_ORDER:
        idx = plotdf.index[plotdf.Family == fam]
        plotdf.loc[idx, "x_plot"] = plotdf.loc[idx, "x_family"].to_numpy() + np.linspace(-0.11, 0.11, len(idx))
        sub = plotdf.loc[idx]
        ax.scatter(
            sub["x_plot"],
            sub["log10_beta_static"],
            s=marker_size,
            color=COLORS[fam],
            edgecolor="white",
            linewidth=0.42,
            zorder=3,
        )
    ax.set_xticks(range(3), ["Ar", "R", "π-bridge"], fontsize=fonts["tick"])
    ax.set_ylabel("log10(βtot / a.u.)", fontsize=fonts["axis"], labelpad=2.5)
    ax.set_title(f"Kruskal–Wallis p = {p_value:.4f}", fontsize=fonts["title"], pad=3.0)
    _style(ax, fonts)
    _point_labels(ax, plotdf, "x_plot", "log10_beta_static", fonts, width, max_radius_pt=48)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Figure 8: dipole-beta split panels.
    stem = "main_mu_beta"
    fig, (ax1, ax2), width = _new_figure(stem, panels=2, width_ratios=[1.12, 1.0])
    fonts = _font_profile(width)
    _scatter(ax1, df, "mu_D", "log10_beta_static", fonts, width)
    rho, p_value = spearmanr(df.mu_D, df.log10_beta_static)
    ax1.set_title("Full range", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax1, "Dipole moment, μ (D)", "log10(βtot / a.u.)", fonts)
    _style(ax1, fonts)
    _point_labels(
        ax1,
        df,
        "mu_D",
        "log10_beta_static",
        fonts,
        width,
        label_mask=df.mu_D > 0.28,
        max_radius_pt=66,
    )
    low = df[df.mu_D <= 0.28].copy()
    _scatter(ax2, low, "mu_D", "log10_beta_static", fonts, width, legend=False)
    ax2.set_xscale("symlog", linthresh=1e-3)
    ax2.set_title("Low-dipole region (μ ≤ 0.28 D)", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax2, "Dipole moment, μ (D; symlog)", "log10(βtot / a.u.)", fonts)
    _style(ax2, fonts)
    _point_labels(ax2, low, "mu_D", "log10_beta_static", fonts, width, max_radius_pt=62)
    fig.suptitle(f"ρ = {rho:.3f}; p = {p_value:.1e}", fontsize=fonts["title"] + 0.4, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.965), w_pad=1.0, pad=0.45)
    paths.append(_save(fig, out, stem))

    # Figure 6: Spearman heat map.
    stem = "main_correlation_heatmap"
    cols = ["Eg_eV", "mu_D", "alpha_iso_au", "delta_alpha_au", "lambda_max_nm", "fmax", "log10_beta_static"]
    labels = ["Eg", "μ", "αiso", "Δα", "λmax", "f", "log β"]
    corr = df[cols].corr(method="spearman")
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    im = ax.imshow(corr, vmin=-1, vmax=1)
    ax.set_xticks(range(len(labels)), labels, rotation=38, ha="right", fontsize=fonts["tick"])
    ax.set_yticks(range(len(labels)), labels, fontsize=fonts["tick"])
    for i in range(len(labels)):
        for j in range(len(labels)):
            value = corr.iloc[i, j]
            ax.text(
                j,
                i,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=fonts["heat"],
                color="white" if abs(value) > 0.62 else "black",
            )
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.035)
    cbar.set_label("Spearman ρ", fontsize=fonts["axis"], labelpad=3)
    cbar.ax.tick_params(labelsize=fonts["tick"], width=0.6, length=2.5)
    ax.set_title("Spearman correlation matrix", fontsize=fonts["title"], pad=3.0)
    fig.tight_layout(pad=0.38)
    # Reserve explicit room for the longest row/column labels at single-column size.
    fig.subplots_adjust(left=0.23, right=0.84, bottom=0.23, top=0.86)
    paths.append(_save(fig, out, stem))

    # Figure S1: PCA.
    stem = "si_pca"
    pcols = ["Eg_eV", "mu_D", "lambda_max_nm", "fmax"]
    scaled = StandardScaler().fit_transform(df[pcols])
    model = PCA(n_components=2).fit(scaled)
    scores = model.transform(scaled)
    explained = 100 * model.explained_variance_ratio_
    pcadf = df.copy()
    pcadf["PC1"] = scores[:, 0]
    pcadf["PC2"] = scores[:, 1]
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, pcadf, "PC1", "PC2", fonts, width)
    _set_labels(ax, f"PC1 ({explained[0]:.1f}%)", f"PC2 ({explained[1]:.1f}%)", fonts)
    ax.set_title("PCA of gap, dipole, and optical descriptors", fontsize=fonts["title"], pad=3.0)
    _style(ax, fonts)
    _point_labels(ax, pcadf, "PC1", "PC2", fonts, width)
    fig.tight_layout(pad=0.42)
    paths.append(_save(fig, out, stem))

    # Figure S3: thickness-mu split panels.
    stem = "si_thickness_mu"
    fig, (ax1, ax2), width = _new_figure(stem, panels=2, width_ratios=[1.12, 1.0])
    fonts = _font_profile(width)
    _scatter(ax1, df, "thickness_A", "mu_D", fonts, width)
    compact = (df.thickness_A <= 0.30) & (df.mu_D <= 0.30)
    ax1.set_title("Full range", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax1, "Principal-axis thickness (Å)", "Permanent dipole moment, μ (D)", fonts)
    _style(ax1, fonts)
    _point_labels(ax1, df, "thickness_A", "mu_D", fonts, width, label_mask=~compact, max_radius_pt=66)
    low = df[compact].copy()
    _scatter(ax2, low, "thickness_A", "mu_D", fonts, width, legend=False)
    ax2.set_xscale("symlog", linthresh=1e-3)
    ax2.set_yscale("log")
    ax2.set_title("Compact/low-polarity region", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax2, "Principal-axis thickness (Å; symlog)", "Permanent dipole moment, μ (D; log)", fonts)
    _style(ax2, fonts)
    _point_labels(ax2, low, "thickness_A", "mu_D", fonts, width, max_radius_pt=62)
    rho, p_value = spearmanr(df.thickness_A, df.mu_D)
    fig.suptitle(f"ρ = {rho:.3f}; p = {p_value:.2e}", fontsize=fonts["title"] + 0.4, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.965), w_pad=1.0, pad=0.45)
    paths.append(_save(fig, out, stem))

    # Figure 5: static versus 1064 nm SHG.
    stem = "dynamic_static_vs_1064"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, df, "beta_static_au", "beta_SHG_1064_au", fonts, width)
    ax.set_xscale("log")
    ax.set_yscale("log")
    rho, p_value = spearmanr(df.beta_static_au, df.beta_SHG_1064_au)
    ax.set_title(f"ρ = {rho:.3f}; p = {p_value:.1e}", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax, "Static βtot (a.u.; log)", "βSHG,1064 (a.u.; log)", fonts)
    _style(ax, fonts)
    _point_labels(ax, df, "beta_static_au", "beta_SHG_1064_au", fonts, width)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Selected wavelength-dispersion ratios.
    stem = "dynamic_532_to_1064_ratios"
    selected = df.dropna(subset=["beta_SHG_532_au"]).copy()
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    x_values = np.arange(len(selected))
    ax.scatter(
        x_values,
        selected["ratio_532_to_1064"],
        s=MARKER_SIZE_WIDE,
        edgecolor="white",
        linewidth=0.42,
        zorder=3,
    )
    ax.set_yscale("log")
    ax.set_ylim(0.6, float(selected["ratio_532_to_1064"].max()) * 1.65)
    ax.set_xticks(x_values, selected["Molecule"], fontsize=fonts["tick"])
    ax.axhline(1, linewidth=0.75, color="0.4")
    ax.set_ylabel("βSHG,532 / βSHG,1064 (log)", fontsize=fonts["axis"], labelpad=3)
    ax.set_xlabel("Molecule", fontsize=fonts["axis"], labelpad=3)
    ax.set_title("Selected wavelength-dispersion ratios", fontsize=fonts["title"], pad=3.0)
    _style(ax, fonts)
    for xi, value in zip(x_values, selected["ratio_532_to_1064"]):
        ax.annotate(
            f"{value:.2f}",
            (xi, value),
            xytext=(0, 7),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=fonts["point"],
        )
    fig.tight_layout(pad=0.45)
    paths.append(_save(fig, out, stem))

    return paths
