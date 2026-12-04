#!/usr/bin/env python3
"""Recursively extract common QC metrics from fastp JSON reports."""

import csv
import json
import re
from pathlib import Path


INPUT_DIR = Path("/public/home/zxy/blacksoil_work/fastp/Fastp_redo")
OUTPUT_FILE = INPUT_DIR / "fastp_qc_summary.tsv"
FAILED_FILE = INPUT_DIR / "fastp_qc_failed.tsv"
MAX_JSON_BYTES = 100 * 1024 * 1024


FIELDS = [
    ("before_total_reads", "summary.before_filtering.total_reads", False),
    ("before_total_bases", "summary.before_filtering.total_bases", False),
    ("before_q20_percent", "summary.before_filtering.q20_rate", True),
    ("before_q30_percent", "summary.before_filtering.q30_rate", True),
    ("before_gc_percent", "summary.before_filtering.gc_content", True),
    ("after_total_reads", "summary.after_filtering.total_reads", False),
    ("after_total_bases", "summary.after_filtering.total_bases", False),
    ("after_q20_percent", "summary.after_filtering.q20_rate", True),
    ("after_q30_percent", "summary.after_filtering.q30_rate", True),
    ("after_gc_percent", "summary.after_filtering.gc_content", True),
    ("passed_filter_reads", "filtering_result.passed_filter_reads", False),
    ("low_quality_reads", "filtering_result.low_quality_reads", False),
    ("too_many_N_reads", "filtering_result.too_many_N_reads", False),
    ("too_short_reads", "filtering_result.too_short_reads", False),
    ("too_long_reads", "filtering_result.too_long_reads", False),
    ("adapter_trimmed_reads", "adapter_cutting.adapter_trimmed_reads", False),
    ("adapter_trimmed_bases", "adapter_cutting.adapter_trimmed_bases", False),
    ("duplication_percent", "duplication.rate", True),
    ("insert_size_peak", "insert_size.peak", False),
]


def nested_value(data, dotted_path):
    """Return a nested JSON value, or NA when the key is absent."""
    value = data
    for key in dotted_path.split("."):
        if not isinstance(value, dict) or key not in value:
            return "NA"
        value = value[key]
    return value


def as_percent(value):
    """Convert a fastp ratio (0-1) to a percentage."""
    try:
        return round(float(value) * 100, 4)
    except (TypeError, ValueError):
        return "NA"


def get_sample_id(path):
    """Prefer an SRR accession found anywhere in the report path."""
    match = re.search(r"SRR\d+", str(path), re.IGNORECASE)
    return match.group(0).upper() if match else path.stem


def main():
    if not INPUT_DIR.is_dir():
        raise SystemExit(f"Input directory does not exist: {INPUT_DIR}")

    json_files = sorted(
        path
        for path in INPUT_DIR.rglob("*")
        if path.is_file() and path.suffix.lower() == ".json"
    )

    rows = []
    failures = []

    for index, json_file in enumerate(json_files, start=1):
        if index == 1 or index % 100 == 0 or index == len(json_files):
            print(
                f"Progress: {index}/{len(json_files)} | extracted: {len(rows)}",
                flush=True,
            )

        try:
            file_size = json_file.stat().st_size
            if file_size == 0:
                failures.append((str(json_file), "empty file"))
                print(f"Skip empty file: {json_file}", flush=True)
                continue
            if file_size > MAX_JSON_BYTES:
                reason = f"file too large ({file_size} bytes)"
                failures.append((str(json_file), reason))
                print(f"Skip {reason}: {json_file}", flush=True)
                continue

            with json_file.open("r", encoding="utf-8") as handle:
                data = json.load(handle)

            if not isinstance(data, dict) or "summary" not in data:
                print(f"Skip non-fastp JSON: {json_file}")
                continue

            row = {
                "sample_id": get_sample_id(json_file),
                "json_file": str(json_file.relative_to(INPUT_DIR)),
            }

            for column, json_path, is_percent in FIELDS:
                value = nested_value(data, json_path)
                row[column] = as_percent(value) if is_percent else value

            rows.append(row)
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
            failures.append((str(json_file), str(error)))
            print(f"Failed: {json_file} -> {error}", flush=True)
        except KeyboardInterrupt:
            print("\nInterrupted: saving the records already extracted...", flush=True)
            break

    rows.sort(key=lambda row: (row["sample_id"], row["json_file"]))
    columns = ["sample_id", "json_file"] + [field[0] for field in FIELDS]

    with OUTPUT_FILE.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    with FAILED_FILE.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["json_file", "reason"])
        writer.writerows(failures)

    print(f"JSON files found: {len(json_files)}")
    print(f"Records extracted: {len(rows)}")
    print(f"Files skipped or failed: {len(failures)}")
    print(f"Output: {OUTPUT_FILE}")
    print(f"Failure log: {FAILED_FILE}")


if __name__ == "__main__":
    main()
