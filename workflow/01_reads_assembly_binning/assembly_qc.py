"""Calculate assembly QC from final contig FASTAs in a directory or a manifest."""

import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter
from pathlib import Path


METRIC_COLUMNS = ("assembly_size_bp", "contigs_n", "contig_N50_bp", "max_contig_bp",
                  "contigs_gt_500_bp_n", "contigs_gt_1000_bp_n")
RUN_ID = re.compile(r"(?<![A-Za-z0-9])(?:SRR|ERR|DRR)[0-9]+(?![A-Za-z0-9])", re.I)
FINAL_FASTA = re.compile(r"(?:(?:.+[._-])?(?:final[._-]contigs|contigs)|"
                         r"(?:SRR|ERR|DRR)[0-9]+)\.(?:fa|fna|fasta)(?:\.gz)?$", re.I)
SKIP_DIR = re.compile(r"(?:K\d+|intermediate_contigs|tmp|bins?|binning|MAGs?|"
                      r"metabat2?|maxbin2?|concoct|dastool|das_tool)(?:[._-].*)?$", re.I)


def contig_lengths(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    length = None
    with opener(path, "rt", encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                if length == 0:
                    raise ValueError(f"Empty FASTA record in {path}")
                if length is not None:
                    yield length
                length = 0
            elif line.strip():
                if length is None:
                    raise ValueError(f"Missing FASTA header in {path}")
                length += len("".join(line.split()))
    if not length:
        raise ValueError(f"Empty FASTA or final record in {path}")
    yield length


def summarize(path):
    counts = Counter(contig_lengths(path))
    total_bp = sum(length * n for length, n in counts.items())
    cumulative_bp = 0
    for length in sorted(counts, reverse=True):
        cumulative_bp += length * counts[length]
        if 2 * cumulative_bp >= total_bp:
            n50 = length
            break
    return (total_bp, sum(counts.values()), n50, max(counts),
            sum(n for length, n in counts.items() if length > 500),
            sum(n for length, n in counts.items() if length > 1000))


def read_runs(run_table):
    with run_table.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "Run" not in (reader.fieldnames or []):
            raise ValueError(f"Expected column Run in {run_table}")
        matches = {}
        for row in reader:
            run = (row["Run"] or "").strip()
            if not RUN_ID.fullmatch(run) or run in matches:
                raise ValueError(f"Invalid or duplicate Run at line {reader.line_num}: {run}")
            matches[run] = []
    if not matches:
        raise ValueError(f"No runs in {run_table}")
    return matches


def scan_runs(directory, run_table, output):
    if not directory.is_dir():
        raise ValueError(f"Assembly directory not found: {directory}")
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")

    def report_walk_error(error):
        raise error

    directory = directory.resolve()
    matches = read_runs(run_table) if run_table else {}
    for parent, dirs, files in os.walk(directory, onerror=report_walk_error):
        dirs[:] = sorted(name for name in dirs if not SKIP_DIR.fullmatch(name))
        for name in sorted(files):
            if not FINAL_FASTA.fullmatch(name):
                continue
            path = Path(parent) / name
            if run_table is None:
                # The relative path also identifies coassemblies and separate assembler runs.
                matches[path.relative_to(directory).as_posix()] = [path]
                continue
            accessions = set(RUN_ID.findall(str(path.relative_to(directory)).upper()))
            if len(accessions) != 1:
                print(f"Unassigned assembly (check Run mapping): {path}", file=sys.stderr)
                continue
            run = next(iter(accessions))
            if run in matches:
                matches[run].append(path)

    if not matches:
        raise ValueError(f"No recognized final contig FASTAs under {directory}. "
                         "For custom filenames, supply an assembly_id/fasta_path TSV.")
    results = []
    for run, paths in matches.items():
        metrics = ("NA",) * len(METRIC_COLUMNS)
        paths.sort()
        if len(paths) == 1:
            print(f"Reading {run}: {paths[0]}", file=sys.stderr, flush=True)
            metrics = summarize(paths[0])
            status = "Available"
        else:
            status = "Multiple candidate files" if paths else "No matching file"
        results.append((run, status, *metrics, " | ".join(map(str, paths))))
    with output.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("assembly_id", "QC_status", *METRIC_COLUMNS, "fasta_path"))
        writer.writerows(results)
    print(f"{output}: {dict(Counter(row[1] for row in results))}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="Assembly directory or assembly_id/fasta_path manifest")
    parser.add_argument("output", type=Path)
    parser.add_argument("--runs", type=Path, help="Discover per-run assemblies using the Run column of this TSV")
    args = parser.parse_args()
    if args.runs is not None or args.manifest.is_dir():
        try:
            scan_runs(args.manifest, args.runs, args.output)
        except (OSError, ValueError, EOFError) as error:
            parser.exit(1, f"Assembly QC failed: {error}\n")
        return
    results = {}
    if not args.manifest.is_file():
        parser.error(f"Manifest not found: {args.manifest.resolve()}. "
                     "Supply a TSV with assembly_id and fasta_path columns.")
    with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"assembly_id", "fasta_path"} <= set(rows.fieldnames or []):
            parser.error("Expected tab-separated columns assembly_id and fasta_path")
        for row in rows:
            assembly = (row["assembly_id"] or "").strip()
            filename = (row["fasta_path"] or "").strip()
            if not assembly or assembly in results or not filename:
                parser.error(f"Missing ID/path or duplicate assembly ID at line {rows.line_num}")
            fasta = args.manifest.parent / filename
            if not fasta.is_file():
                parser.error(f"FASTA not found for {assembly} at line {rows.line_num}: "
                             f"{fasta.resolve()}")
            results[assembly] = summarize(fasta)
    if not results:
        parser.error("Manifest has no assemblies. Add one tab-separated row per assembly "
                     "with its ID and the path to its pre-binning contig FASTA.")
    with args.output.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("assembly_id", *METRIC_COLUMNS))
        for assembly, metrics in results.items():
            writer.writerow((assembly, *metrics))


if __name__ == "__main__":
    main()
