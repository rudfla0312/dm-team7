"""Shared rendering settings for the Louvain and SVD report figures."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

BLUE, GREEN, ORANGE = "#245794", "#007B75", "#B44D23"
COLORS = [BLUE, GREEN, ORANGE]
METRICS = ["Recall@10", "NDCG@10"]
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
    "axes.spines.right": False, "axes.titleweight": "bold", "axes.labelcolor": "#293548",
    "text.color": "#19263A", "axes.edgecolor": "#A4B0C0", "pdf.fonttype": 42,
    "legend.frameon": False, "savefig.facecolor": "white",
})


def layout(title, n=1, width=7.2):
    fig, axes = plt.subplots(1, n, figsize=(width, 3.45), squeeze=False, layout="constrained")
    fig.suptitle(title, fontsize=13, fontweight="bold")
    for ax in axes[0]:
        ax.grid(axis="y", color="#DCE4EC", linewidth=.7)
        ax.set_axisbelow(True)
    return fig, axes[0]


def pct(ax, label=None):
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    if label:
        ax.set_ylabel(label)


def lines(ax, x, series, labels):
    for i, (values, label) in enumerate(zip(series, labels)):
        ax.plot(x, values, color=COLORS[i], marker=["o", "s", "^"][i],
                linestyle=["-", "--", ":"][i], linewidth=1.8, label=label)
    if len(labels) > 1:
        ax.legend(loc="best", fontsize=8)


def bars(ax, categories, series, labels, maximum):
    width = .66 / len(series)
    for j, (values, label) in enumerate(zip(series, labels)):
        pos = [i + (j - (len(series) - 1) / 2) * width for i in range(len(categories))]
        ax.bar(pos, values, width, color=COLORS[j], label=label, hatch=["", "//", ".."][j])
    ax.set_xticks(range(len(categories)), categories, fontsize=8)
    ax.set_ylim(0, maximum)
    if len(series) > 1:
        ax.legend(fontsize=8, loc="upper right")
    pct(ax)


def column(rows, name):
    return [float(row[name]) for row in rows]


def save(fig, directory, name):
    directory.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(directory / f"{name}.{ext}", dpi=300)
    plt.close(fig)
