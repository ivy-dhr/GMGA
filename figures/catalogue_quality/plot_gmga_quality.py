"""Plot catalogue-wide CheckM2 metrics and representative-only GTDB assignments."""
import argparse
import csv
import re
from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Bbox


ROOT = Path(__file__).resolve().parent
METRICS = ("Completeness", "Contamination", "Genome_Size", "Contig_N50", "Total_Contigs")
RNA_METRICS = ("Num_16S", "Num_23S", "Num_5S", "Total_tRNA")
# Display name, input field and GTDB rank prefix
RANKS = [
    ("Domain", "classification", "d__"), ("Phylum", "Phylum", "p__"),
    ("Class", "class", "c__"), ("Order", "order", "o__"),
    ("Family", "family", "f__"), ("Genus", "genus", "g__"),
    ("Species", "species", "s__"),
]
ABSENT = {"", "-", "na", "n/a", "none", "null", "nan", "unknown", "unassigned", "unclassified"}
RED, BLUE, GREY = "#E83940", "#2956A3", "#BFC4C9"


def read_tsv(path, required):
    with path.open("rb") as handle:
        encoding = "utf-16" if handle.read(2) in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig"
    with path.open(encoding=encoding, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path.name} is missing columns {sorted(missing)}")
        records = list(reader)
    if not records:
        raise ValueError(f"{path.name} is empty")
    return records


def merge_rna_counts(checkm_path, rrna_path, trna_path):
    """Refresh the RNA columns by exact genome ID before replacing the catalogue file."""
    checkm_rows = read_tsv(checkm_path, ["user_genome", *METRICS])
    rrna_rows = read_tsv(rrna_path, ["Genome", "Num_16S", "Num_23S", "Num_5S", "Pass_rRNA"])
    trna_rows = read_tsv(trna_path, ["Genome", "Total_tRNA", "Pass_tRNA"])
    rrna = index_by_key(rrna_rows, "Genome", rrna_path)
    trna = index_by_key(trna_rows, "Genome", trna_path)
    checkm_ids = index_by_key(checkm_rows, "user_genome", checkm_path).keys()
    missing_rrna = checkm_ids - rrna.keys()
    missing_trna = checkm_ids - trna.keys()
    if missing_rrna or missing_trna:
        raise ValueError(
            f"RNA records missing for {len(missing_rrna)} rRNA and {len(missing_trna)} tRNA MAGs"
        )
    for row in checkm_rows:
        mag = row["user_genome"].strip()
        counts = {field: int(rrna[mag][field]) for field in RNA_METRICS[:3]}
        counts["Total_tRNA"] = int(trna[mag]["Total_tRNA"])
        if min(counts.values()) < 0:
            raise ValueError(f"Negative RNA count for {mag}")
        row.update(counts)
        row["Pass_rRNA"] = rrna[mag]["Pass_rRNA"]
        row["Pass_tRNA"] = trna[mag]["Pass_tRNA"]
        high = meets_high_quality(float(row["Completeness"]), float(row["Contamination"]), counts)
        row["Pass_HQ_RNA_count_criteria"] = "YES" if high else "NO"
    with NamedTemporaryFile(dir=checkm_path.parent, delete=False, mode="w",
                            encoding="utf-8", newline="") as handle:
        temp = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=list(checkm_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(checkm_rows)
    temp.replace(checkm_path)


def index_by_key(records, key, source):
    indexed = {}
    for row in records:
        value = row[key].strip()
        if not value or value in indexed:
            raise ValueError(f"{source.name}: duplicate or empty {key} {value!r}")
        indexed[value] = row
    return indexed


def assigned(value, prefix):
    value = value.strip()
    if value.lower() in ABSENT:
        return False
    if not value.startswith(prefix):
        raise ValueError(f"Expected {prefix!r} rank prefix in {value!r}")
    return value[len(prefix):].strip().lower() not in ABSENT


def load_data(checkm, taxonomy, fastp, run_list=ROOT / "gmga_run_ids.txt"):
    mags = index_by_key(read_tsv(checkm, ["user_genome", *METRICS, *RNA_METRICS]),
                        "user_genome", checkm)
    reps = index_by_key(read_tsv(taxonomy, ["user_genome", *(r[1] for r in RANKS)]),
                        "user_genome", taxonomy)
    missing = reps.keys() - mags.keys()
    if missing:
        raise ValueError(f"{len(missing)} annotated MAGs absent from CheckM2, e.g. {min(missing)}")
    metrics = {}
    for field in METRICS:
        values = np.array([float(row[field]) for row in mags.values()])
        if not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError(f"Invalid CheckM2 values in {field}")
        if field in ("Genome_Size", "Contig_N50", "Total_Contigs") and np.any(values == 0):
            raise ValueError(f"{field} must be positive")
        metrics[field] = values
    for field in RNA_METRICS:
        values = np.array([float(row[field]) for row in mags.values()])
        if not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values)):
            raise ValueError(f"Invalid integer RNA values in {field}")
        metrics[field] = values.astype(int)

    qc_runs = {row["sample_id"].strip() for row in read_tsv(fastp, ["sample_id"])}
    counts = Counter()
    for mag in mags:
        match = re.fullmatch(r"((?:SRR|ERR|DRR)\d+)_bin\.\d+", mag)
        if not match:
            raise ValueError(f"Cannot extract run accession from {mag!r}")
        counts[match[1]] += 1
    if any(not re.fullmatch(r"(?:SRR|ERR|DRR)\d+", run) for run in qc_runs):
        raise ValueError("Unexpected sample_id in fastp run list")
    selected_runs = run_list.read_text(encoding="utf-8-sig").split()
    if not selected_runs or any(not re.fullmatch(r"(?:SRR|ERR|DRR)\d+", run) for run in selected_runs):
        raise ValueError(f"Expected sequencing run accessions in {run_list}")
    if len(selected_runs) != len(set(selected_runs)):
        raise ValueError(f"Duplicate run accession in {run_list}")
    runs = [(run, counts[run], int(run in qc_runs)) for run in selected_runs]
    assignments = [(rank, sum(assigned(row[field], prefix) for row in reps.values()))
                   for rank, field, prefix in RANKS]
    phyla = Counter()
    for row in reps.values():
        domain = row["classification"].strip()
        phylum = row["Phylum"].strip()
        domain_name = domain[3:] if assigned(domain, "d__") else "Unassigned domain"
        phylum_name = phylum[3:] if assigned(phylum, "p__") else "Unassigned"
        phyla[domain_name, phylum_name] += 1
    return metrics, runs, assignments, phyla


def meets_high_quality(completeness, contamination, metrics):
    return (
        (completeness > 90) & (contamination < 5)
        & (metrics["Num_16S"] >= 1)
        & (metrics["Num_23S"] >= 1)
        & (metrics["Num_5S"] >= 1)
        & (metrics["Total_tRNA"] >= 18)
    )


def quality_groups(metrics, *, use_rna=True):
    completeness = metrics["Completeness"]
    contamination = metrics["Contamination"]
    if use_rna:
        high = meets_high_quality(completeness, contamination, metrics)
    else:
        high = (completeness >= 90) & (contamination < 5)
    medium = (completeness >= 50) & (contamination < 10) & ~high
    groups = [
        ("High-quality candidate", RED, high),
        ("Medium quality", BLUE, medium),
        ("Below medium quality", GREY, ~(high | medium)),
    ]
    return [(name, color, mask) for name, color, mask in groups if mask.any()]


def panel_label(fig, x, y, letter):
    fig.text(x, y, letter, fontsize=18, fontweight="bold", va="top")


def draw_quality(fig, metrics):
    groups = quality_groups(metrics)
    n_mags = len(metrics["Completeness"])
    counts = {name: int(mask.sum()) for name, _, mask in groups}
    ax = fig.add_axes([0.035, 0.615, 0.31, 0.28])
    ax.pie([mask.sum() for _, _, mask in groups], colors=[color for _, color, _ in groups],
           startangle=90, counterclock=False, radius=1, wedgeprops={"width": 0.39})
    ax.text(0, 0, f"{n_mags:,}\nMAGs", ha="center", va="center", fontsize=17, weight="bold")
    def caption(y, name, title, rule, color):
        count = counts.get(name, 0)
        fig.text(0.19, y, f"{count:,} {title} ({count/n_mags:.2%})", ha="center", va="bottom",
                 weight="bold", color=color, fontsize=12)
        fig.text(0.19, y - 0.006, rule, ha="center", va="top", linespacing=1.35)
    caption(0.920, "Medium quality", "medium-quality MAGs",
            "Completeness ≥ 50%, contamination < 10%\nHigh-quality candidates excluded", BLUE)
    caption(0.615, "High-quality candidate", "high-quality candidates",
            "Completeness > 90%, contamination < 5%\n16S, 23S and 5S rRNA genes present\n≥ 18 total tRNA genes", RED)
    if "Below medium quality" in counts:
        fig.text(0.19, 0.544, f"{counts['Below medium quality']:,} below medium quality", ha="center")

    groups = quality_groups(metrics, use_rna=False)
    boxes = fig.add_gridspec(5, 1, left=0.405, right=0.965, top=0.96, bottom=0.554, hspace=1.12)
    titles = ["Completeness (%)", "Contamination (%)", "Genome size (bp)",
              "Contig N50 (bp)", "Total contigs (n)"]
    rng = np.random.default_rng(2026)
    for i, (field, title) in enumerate(zip(METRICS, titles)):
        ax = fig.add_subplot(boxes[i, 0])
        if i >= 2:
            ax.set_xscale("log")
        for index, (_, color, mask) in enumerate(groups):
            y = len(groups) - index
            values = metrics[field][mask]
            ax.scatter(values, y + rng.uniform(-0.13, 0.13, len(values)), s=3,
                       color=color, alpha=0.30, linewidths=0, rasterized=True)
            ax.boxplot(values, positions=[y], widths=0.51, orientation="horizontal",
                       patch_artist=True, manage_ticks=False, showfliers=False, showcaps=False,
                       boxprops={"facecolor": color, "edgecolor": "#202020", "linewidth": 0.9},
                       whiskerprops={"color": "#202020", "linewidth": 0.8},
                       medianprops={"color": "black", "linewidth": 1.2})
        if i < 2:
            ax.axvline((90, 5)[i], ls="--", color="#555555", lw=0.8)
        ax.set(yticks=[], ylim=(0.48, len(groups) + 0.48))
        ax.spines["left"].set_visible(False)
        ax.set_title(title, fontsize=11, pad=2)
        ax.tick_params(axis="x", labelsize=9, pad=1)
        ax.margins(x=0.025)
    handles = [Patch(facecolor=color, edgecolor="#222222", linewidth=0.65, label=name)
               for name, color, _ in groups]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.50, 0.51), ncols=len(handles),
               title="Panel B groups by completeness and contamination", frameon=False,
               handlelength=1.25, columnspacing=2.2)


def draw_phyla(fig, phyla):
    # Keep unassigned ranks explicit and rank only named phyla within each domain.
    domains = sorted({domain for domain, _ in phyla},
                     key=lambda d: ({"Bacteria": 0, "Archaea": 1}.get(d, 2), d))
    ax = fig.add_axes([0.083, 0.339, 0.882, 0.122])
    labels, values, colors = [], [], []
    for domain in domains:
        start = len(labels)
        entries = {p: n for (d, p), n in phyla.items() if d == domain}
        unassigned = entries.pop("Unassigned", 0)
        ranked = sorted(entries.items(), key=lambda pair: (-pair[1], pair[0]))
        keep = 10 if domain == "Bacteria" else 5
        base = {"Bacteria": BLUE, "Archaea": RED}.get(domain, "#707780")
        for (name, count), fade in zip(ranked[:keep], np.linspace(0, 0.52, len(ranked[:keep]))):
            labels.append(name)
            values.append(count)
            colors.append((1 - fade) * np.array(to_rgb(base)) + fade)
        for name, count in [("Others", sum(n for _, n in ranked[keep:])), ("Unassigned", unassigned)]:
            if count:
                labels.append(name)
                values.append(count)
                colors.append("#D0D2D4" if name == "Others" else "#909498")
        end = len(labels) - 1
        trans = ax.get_xaxis_transform()
        ax.plot([start - 0.4, end + 0.4], [1, 1], color=base, transform=trans, clip_on=False, lw=1.1)
        ax.text((start + end) / 2, 1.036, f"{domain} (n = {sum(phyla[d, p] for d, p in phyla if d == domain):,})",
                color=base, ha="center", transform=trans, fontsize=11)
        if start:
            ax.axvline(start - 0.5, color="#888888", ls="--", lw=0.8)
    ax.set_yscale("log")
    # Start below one so single representatives remain visible on the log axis.
    x = np.arange(len(values))
    ax.bar(x, np.array(values) - 0.68, bottom=0.68, color=colors, width=0.72)
    for pos, n in zip(x, values):
        ax.annotate(f"{n:,}", (pos, n), xytext=(0, 3), textcoords="offset points",
                    ha="center", fontsize=8)
    ax.set(xticks=x, xticklabels=labels, ylabel="Representative MAGs (n)",
           ylim=(0.68, max(values) * 2.25), xlim=(-0.65, len(labels) - 0.35))
    plt.setp(ax.get_xticklabels(), rotation=42, ha="right", rotation_mode="anchor", fontsize=8)


def draw(metrics, runs, assignments, phyla):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
        "axes.spines.right": False, "axes.linewidth": 0.8, "pdf.fonttype": 42,
    })
    n_reps = sum(phyla.values())
    fig = plt.figure(figsize=(12, 13), facecolor="white")
    panel_label(fig, 0.024, 0.984, "A")
    panel_label(fig, 0.367, 0.984, "B")
    draw_quality(fig, metrics)
    panel_label(fig, 0.024, 0.494, "C")
    draw_phyla(fig, phyla)

    panel_label(fig, 0.024, 0.237, "D")
    panel_label(fig, 0.519, 0.237, "E")
    ax = fig.add_axes([0.083, 0.058, 0.365, 0.145])
    abundances = [n for _, n, _ in runs]
    labels = ["0", "1", "2–5", "6–10", "11–20", "21–50", ">50"]
    heights, _ = np.histogram(abundances, bins=[0, 1, 2, 6, 11, 21, 51, np.inf])
    bars = ax.bar(labels, heights, color=BLUE, width=0.72)
    ax.bar_label(bars, padding=3, fontsize=9)
    ax.set(xlabel="Catalogue MAGs per sequencing run", ylabel="Number of runs",
           ylim=(0, max(heights) * 1.2))
    ax.set_title(f"MAG recovery across {len(runs):,} sequencing runs", fontsize=11, pad=9)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))

    ax = fig.add_axes([0.604, 0.058, 0.361, 0.145])
    ranks, counts = zip(*assignments)
    rates = 100 * np.array(counts) / n_reps
    bars = ax.barh(ranks, rates, color="#52687A", height=0.66)
    ax.invert_yaxis()
    for bar, rate in zip(bars, rates):
        inside = rate >= 35
        ax.text(rate - 1.8 if inside else rate + 1.8, bar.get_y() + bar.get_height() / 2,
                f"{rate:.2f}%", ha="right" if inside else "left", va="center", fontsize=8,
                color="white" if inside else "#111111")
    ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], xlabel="Representatives assigned (%)")
    ax.set_title(f"Taxonomic assignment of {n_reps:,} representative MAGs", fontsize=11, pad=9)
    return fig


def write_table(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkm", type=Path, default=ROOT / "checkm2_3788.tsv")
    parser.add_argument("--refresh-rna", action="store_true",
                        help="Update RNA columns in the CheckM2 file before plotting")
    parser.add_argument("--rrna", type=Path, default=ROOT / "rRNA_count.tsv")
    parser.add_argument("--trna", type=Path, default=ROOT / "tRNA_count.tsv")
    parser.add_argument("--taxonomy", type=Path, default=ROOT / "2098_Species Annotation.tsv")
    parser.add_argument("--fastp", type=Path, default=ROOT / "fastp_qc_summary_merge.tsv")
    parser.add_argument("--run-list", type=Path, default=ROOT / "gmga_run_ids.txt",
                        help="Sequencing runs included in panel D (one accession per line)")
    parser.add_argument("--outdir", type=Path, default=ROOT / "gmga_quality_reference_style")
    args = parser.parse_args()
    if args.refresh_rna:
        merge_rna_counts(args.checkm, args.rrna, args.trna)
    metrics, runs, assignments, phyla = load_data(args.checkm, args.taxonomy, args.fastp, args.run_list)
    n_reps = sum(phyla.values())
    fig = draw(metrics, runs, assignments, phyla)
    args.outdir.mkdir(parents=True, exist_ok=True)
    for extension in ["pdf", "png"]:
        fig.savefig(args.outdir / f"GMGA_catalogue_quality.{extension}", dpi=450, facecolor="white")
        fig.savefig(args.outdir / f"GMGA_panel_A.{extension}", dpi=450, facecolor="white",
                    bbox_inches=Bbox.from_extents(0.10, 6.98, 4.36, 12.92))
    plt.close(fig)
    write_table(args.outdir / "mags_per_run.tsv", ["run", "n_catalogue_mags", "in_fastp"], runs)
    write_table(args.outdir / "taxonomic_assignment.tsv",
                ["rank", "assigned_representatives", "total_representatives", "percent_assigned"],
                [(rank, n, n_reps, f"{100 * n / n_reps:.6f}") for rank, n in assignments])
    print(f"Saved figure and tables to {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
