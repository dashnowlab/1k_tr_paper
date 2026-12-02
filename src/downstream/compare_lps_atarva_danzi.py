#!/usr/bin/env python3
"""Compare native ATaRVa and Danzi LPS measurements per locus.

The input is a merged multisample ATaRVa VCF.  Native ATaRVa values come
directly from FORMAT/LPM (the LPS motif) and FORMAT/LPS (its copy count).
Danzi LPS is calculated from the allele sequence selected by GT from REF/ALT,
following ZuchnerLab/AoU_TRs_PLVI_Manuscript scripts/calculateLPS.py.

The output has one row per VCF locus.  Each method is summarized in base pairs,
in copies of its raw reported motif, and in copies of its canonical primitive
motif.  Motifs are canonicalized by reducing composite motifs to their primitive
unit and taking the lexicographically smallest cyclic rotation across both
strands.  Canonicalization does not change either method's LPS search.
"""

from __future__ import annotations

import argparse
import gzip
import math
import re
import sys
import time
from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Optional, Sequence, TextIO

import numpy as np


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
THREE_CONSECUTIVE_KMER_RE = re.compile(r"\b(\w+)\s+\1\b\s\1\b")

LOCUS_COLUMNS = [
    "chrom",
    "pos",
    "start",
    "end",
    "locus_id",
    "catalog_motif",
    "catalog_motif_length",
    "ref_length_bp",
    "vcf_total_samples",
    "vcf_called_samples",
    "vcf_called_alleles",
]

SUMMARY_SUFFIXES = [
    "n",
    "min",
    "median",
    "mean",
    "stdev",
    "variance",
    "p99",
    "max",
    "range",
    "iqr",
    "mode",
    "unique_lengths",
    "histogram",
]

QC_COLUMNS = [
    "atarva_missing_alleles",
    "atarva_coverage",
    "danzi_missing_alleles",
    "danzi_coverage",
    "paired_alleles",
    "paired_fraction_of_called",
    "paired_mean_danzi_minus_atarva_bp",
    "paired_median_danzi_minus_atarva_bp",
    "paired_mean_absolute_difference_bp",
    "paired_exact_lps_bp_count",
    "paired_exact_lps_bp_fraction",
    "paired_same_canonical_motif_count",
    "paired_same_canonical_motif_fraction",
    "paired_danzi_smaller_count",
    "paired_equal_count",
    "paired_danzi_larger_count",
]

OUTPUT_COLUMNS = (
    LOCUS_COLUMNS
    + [f"atarva_lps_bp_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [f"atarva_lps_native_repeats_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [f"atarva_lps_canonical_repeats_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [f"danzi_lps_bp_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [f"danzi_lps_raw_repeats_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [f"danzi_lps_canonical_repeats_{suffix}" for suffix in SUMMARY_SUFFIXES]
    + [
        "atarva_lpm_motif_histogram",
        "atarva_lpm_canonical_motif_histogram",
        "danzi_lps_motif_histogram",
        "danzi_lps_canonical_motif_histogram",
    ]
    + QC_COLUMNS
)


@dataclass(frozen=True)
class AlleleMeasurement:
    lps_bp: float
    raw_repeats: float
    canonical_repeats: float
    raw_motif: str
    canonical_motif: str


@dataclass
class LocusMeasurements:
    chrom: str
    pos: int
    start: int
    end: int
    locus_id: str
    catalog_motif: str
    ref_length: int
    total_samples: int
    called_samples: int
    called_alleles: int
    atarva: list[AlleleMeasurement]
    danzi: list[AlleleMeasurement]
    paired: list[tuple[AlleleMeasurement, AlleleMeasurement]]


def _warn(message: str) -> None:
    print(f"WARNING: {message}", file=sys.stderr)


def _parse_info(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    if text == ".":
        return result
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = ""
    return result


def _called_genotype_alleles(genotype: str) -> list[str]:
    if genotype in {"", ".", "./.", ".|."}:
        return []
    return [value for value in genotype.replace("|", "/").split("/") if value != "."]


def _split_allele_values(value: Optional[str]) -> list[str]:
    if value in {None, "", "."}:
        return []
    return str(value).split(",")


def _align_values_to_genotype(
    values: Sequence[str], genotype_alleles: Sequence[str]
) -> list[Optional[str]]:
    """Align a FORMAT allele list to GT, including ATaRVa homozygous compression."""
    ploidy = len(genotype_alleles)
    if ploidy == 0:
        return []
    if len(values) == ploidy:
        return list(values)
    if len(values) == 1 and ploidy > 1 and len(set(genotype_alleles)) == 1:
        return [values[0]] * ploidy
    return [values[index] if index < len(values) else None for index in range(ploidy)]


def _parse_finite_float(value: Optional[str]) -> Optional[float]:
    if value in {None, "", ".", "None", "nan", "NaN"}:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _primitive_motif(motif: str) -> str:
    motif = motif.upper()
    for length in range(1, len(motif) + 1):
        if len(motif) % length == 0 and motif[:length] * (len(motif) // length) == motif:
            return motif[:length]
    return motif


def canonical_motif(motif: str) -> str:
    """Reduce a motif, then canonicalize cyclic rotations across both strands."""
    if not motif or motif in {".", "None"}:
        return ""
    primitive = _primitive_motif(motif)
    reverse_complement = primitive.translate(DNA_COMPLEMENT)[::-1]
    equivalents = []
    for sequence in (primitive, reverse_complement):
        equivalents.extend(sequence[index:] + sequence[:index] for index in range(len(sequence)))
    return min(equivalents)


def danzi_lps(allele: str, reference_motifs: Sequence[str]) -> Optional[tuple[int, str]]:
    """Faithfully apply the released Danzi calculateLPS.py allele algorithm.

    The returned length is in base pairs.  This intentionally retains the
    reference-motif ordering, >50% early return, phase-zero novel k-mer search,
    and strict exact matching of the source implementation.
    """
    if not allele or allele == ".":
        return None

    span_covered = 0
    top_lps_length = 0
    top_lps_motif = ""

    for motif in reference_motifs:
        if not motif:
            continue
        matches = re.findall(f"(?:{re.escape(motif)})+", allele)
        if not matches:
            continue
        current_max_match = max(matches, key=len)
        if len(current_max_match) > 0.5 * len(allele):
            return len(current_max_match), motif
        span_covered += sum(len(value) for value in matches)
        if len(current_max_match) > top_lps_length:
            top_lps_length = len(current_max_match)
            top_lps_motif = motif

    if (len(allele) - span_covered) > top_lps_length:
        max_kmer_length = min(20, len(allele) // 3)
        for kmer_length in range(1, max_kmer_length + 1):
            words = " ".join(re.findall("." * kmer_length, allele))
            novel_motifs = THREE_CONSECUTIVE_KMER_RE.findall(words)
            for motif in set(novel_motifs):
                matches = re.findall(f"(?:{re.escape(motif)})+", allele)
                if not matches:
                    continue
                current_max_match = max(matches, key=len)
                if len(current_max_match) > 0.5 * len(allele):
                    return len(current_max_match), motif
                if len(current_max_match) > top_lps_length:
                    top_lps_length = len(current_max_match)
                    top_lps_motif = motif

    if top_lps_length <= 0 or not top_lps_motif:
        return None
    return top_lps_length, top_lps_motif


def _atarva_measurement(
    motif_value: Optional[str], copies_value: Optional[str], catalog_motif: str
) -> Optional[AlleleMeasurement]:
    copies = _parse_finite_float(copies_value)
    motif = "" if motif_value in {None, "", ".", "None"} else str(motif_value)
    if copies is None:
        return None
    if copies < 0:
        return None
    if not motif and copies == 0:
        motif = catalog_motif
    if not motif:
        return None
    canonical = canonical_motif(motif)
    if not canonical:
        return None
    return AlleleMeasurement(
        lps_bp=copies * len(motif),
        raw_repeats=copies,
        canonical_repeats=(copies * len(motif)) / len(canonical),
        raw_motif=motif,
        canonical_motif=canonical,
    )


def _danzi_measurement(
    allele_sequence: Optional[str], reference_motifs: Sequence[str]
) -> Optional[AlleleMeasurement]:
    if allele_sequence is None or allele_sequence.startswith("<"):
        return None
    result = danzi_lps(allele_sequence, reference_motifs)
    if result is None:
        return None
    lps_bp, raw_motif = result
    canonical = canonical_motif(raw_motif)
    if not canonical:
        return None
    return AlleleMeasurement(
        lps_bp=float(lps_bp),
        raw_repeats=lps_bp / len(raw_motif),
        canonical_repeats=lps_bp / len(canonical),
        raw_motif=raw_motif,
        canonical_motif=canonical,
    )


def _allele_sequences(ref: str, alt: str) -> list[Optional[str]]:
    sequences: list[Optional[str]] = [ref]
    if alt not in {"", "."}:
        sequences.extend(None if value.startswith("<") else value for value in alt.split(","))
    return sequences


def _sample_measurements(
    sample_text: str,
    format_keys: Sequence[str],
    allele_sequences: Sequence[Optional[str]],
    reference_motifs: Sequence[str],
    catalog_motif: str,
    danzi_cache: dict[str, Optional[AlleleMeasurement]],
) -> tuple[int, list[Optional[AlleleMeasurement]], list[Optional[AlleleMeasurement]]]:
    if sample_text in {"", "."}:
        return 0, [], []
    sample_values = sample_text.split(":")
    fields = {
        key: sample_values[index] if index < len(sample_values) else "."
        for index, key in enumerate(format_keys)
    }
    genotype_alleles = _called_genotype_alleles(fields.get("GT", "."))
    if not genotype_alleles:
        return 0, [], []

    lpm_values = _align_values_to_genotype(
        _split_allele_values(fields.get("LPM")), genotype_alleles
    )
    lps_values = _align_values_to_genotype(
        _split_allele_values(fields.get("LPS")), genotype_alleles
    )

    atarva_results: list[Optional[AlleleMeasurement]] = []
    danzi_results: list[Optional[AlleleMeasurement]] = []
    for index, allele_index_text in enumerate(genotype_alleles):
        motif_value = lpm_values[index] if index < len(lpm_values) else None
        copies_value = lps_values[index] if index < len(lps_values) else None
        atarva_results.append(_atarva_measurement(motif_value, copies_value, catalog_motif))

        try:
            allele_index = int(allele_index_text)
        except ValueError:
            sequence = None
        else:
            sequence = allele_sequences[allele_index] if allele_index < len(allele_sequences) else None
        if sequence is None:
            danzi_results.append(None)
        else:
            if sequence not in danzi_cache:
                danzi_cache[sequence] = _danzi_measurement(sequence, reference_motifs)
            danzi_results.append(danzi_cache[sequence])

    return len(genotype_alleles), atarva_results, danzi_results


def _validate_motif_size_bounds(
    min_motif_size: Optional[int], max_motif_size: Optional[int]
) -> None:
    if min_motif_size is not None and min_motif_size < 1:
        raise ValueError(f"--min-motif-size must be >= 1, got {min_motif_size}")
    if max_motif_size is not None and max_motif_size < 1:
        raise ValueError(f"--max-motif-size must be >= 1, got {max_motif_size}")
    if (
        min_motif_size is not None
        and max_motif_size is not None
        and min_motif_size > max_motif_size
    ):
        raise ValueError(
            f"--min-motif-size ({min_motif_size}) cannot exceed --max-motif-size ({max_motif_size})"
        )


def _parse_locus(
    fields: Sequence[str],
    line_number: int,
    samples: Sequence[str],
    sample_indexes: Sequence[int],
    min_motif_size: Optional[int] = None,
    max_motif_size: Optional[int] = None,
) -> Optional[LocusMeasurements]:
    expected_columns = 9 + len(samples)
    normalized = list(fields)
    while len(normalized) > expected_columns and normalized[-1] == "":
        normalized.pop()
    if len(normalized) != expected_columns:
        raise ValueError(
            f"line {line_number}: expected {expected_columns} columns, found {len(normalized)}"
        )

    chrom, pos_text, record_id, ref, alt, _qual, _filter, info_text, format_text = normalized[:9]
    try:
        pos = int(pos_text)
    except ValueError as error:
        raise ValueError(f"line {line_number}: invalid POS {pos_text!r}") from error
    info = _parse_info(info_text)
    catalog_motif = info.get("MOTIF", "")
    if not catalog_motif:
        raise ValueError(f"line {line_number}: missing INFO/MOTIF")
    reference_motifs = [value for value in catalog_motif.split(",") if value]
    primary_motif = reference_motifs[0]
    motif_size = len(primary_motif)
    if (min_motif_size is not None and motif_size < min_motif_size) or (
        max_motif_size is not None and motif_size > max_motif_size
    ):
        return None
    try:
        start = int(info.get("START", pos - 1))
        end = int(info.get("END", start + len(ref)))
    except ValueError as error:
        raise ValueError(f"line {line_number}: invalid INFO/START or INFO/END") from error
    locus_id = info.get("ID") or (record_id if record_id != "." else f"{chrom}-{start}-{end}-{primary_motif}")
    if locus_id == ".":
        locus_id = f"{chrom}-{start}-{end}-{primary_motif}"

    format_keys = format_text.split(":")
    required = {"GT", "LPM", "LPS"}
    if not required.issubset(format_keys):
        missing = ", ".join(sorted(required - set(format_keys)))
        raise ValueError(f"line {line_number}: FORMAT is missing {missing}")

    sequences = _allele_sequences(ref, alt)
    danzi_cache: dict[str, Optional[AlleleMeasurement]] = {}
    called_samples = 0
    called_alleles = 0
    atarva: list[AlleleMeasurement] = []
    danzi: list[AlleleMeasurement] = []
    paired: list[tuple[AlleleMeasurement, AlleleMeasurement]] = []

    for sample_index in sample_indexes:
        sample_text = normalized[9 + sample_index]
        sample_called, sample_atarva, sample_danzi = _sample_measurements(
            sample_text,
            format_keys,
            sequences,
            reference_motifs,
            primary_motif,
            danzi_cache,
        )
        if sample_called:
            called_samples += 1
            called_alleles += sample_called
        for atarva_value, danzi_value in zip(sample_atarva, sample_danzi):
            if atarva_value is not None:
                atarva.append(atarva_value)
            if danzi_value is not None:
                danzi.append(danzi_value)
            if atarva_value is not None and danzi_value is not None:
                paired.append((atarva_value, danzi_value))

    return LocusMeasurements(
        chrom=chrom,
        pos=pos,
        start=start,
        end=end,
        locus_id=locus_id,
        catalog_motif=primary_motif,
        ref_length=len(ref),
        total_samples=len(sample_indexes),
        called_samples=called_samples,
        called_alleles=called_alleles,
        atarva=atarva,
        danzi=danzi,
        paired=paired,
    )


def _format_number(value: float) -> str:
    if not math.isfinite(float(value)):
        return "."
    if math.isclose(float(value), round(float(value)), abs_tol=1e-12):
        return str(int(round(float(value))))
    return f"{float(value):.6g}"


def _quantile(array: np.ndarray, probability: float) -> float:
    try:
        return float(np.quantile(array, probability, method="nearest"))
    except TypeError:  # NumPy < 1.22
        return float(np.quantile(array, probability, interpolation="nearest"))


def _numeric_histogram(values: Sequence[float]) -> str:
    counts = Counter(float(value) for value in values)
    return ",".join(f"{_format_number(value)}x:{counts[value]}" for value in sorted(counts)) or "."


def _motif_histogram(values: Sequence[str]) -> str:
    counts = Counter(value for value in values if value)
    return ",".join(f"{value}:{counts[value]}" for value in sorted(counts)) or "."


def _summary(values: Sequence[float]) -> list[str]:
    if not values:
        return ["0"] + ["."] * (len(SUMMARY_SUFFIXES) - 1)
    array = np.asarray(values, dtype=float)
    counts = Counter(float(value) for value in values)
    max_count = max(counts.values())
    mode = min(value for value, count in counts.items() if count == max_count)
    stdev = float(np.std(array, ddof=1)) if len(array) > 1 else math.nan
    variance = float(np.var(array, ddof=1)) if len(array) > 1 else math.nan
    q25 = _quantile(array, 0.25)
    q75 = _quantile(array, 0.75)
    minimum = float(np.min(array))
    maximum = float(np.max(array))
    return [
        str(len(values)),
        _format_number(minimum),
        _format_number(float(np.median(array))),
        _format_number(float(np.mean(array))),
        _format_number(stdev),
        _format_number(variance),
        _format_number(_quantile(array, 0.99)),
        _format_number(maximum),
        _format_number(maximum - minimum),
        _format_number(q75 - q25),
        _format_number(mode),
        str(len(counts)),
        _numeric_histogram(values),
    ]


def _fraction(numerator: int, denominator: int) -> str:
    return _format_number(numerator / denominator) if denominator else "."


def _comparison_fields(locus: LocusMeasurements) -> list[str]:
    paired_n = len(locus.paired)
    if not paired_n:
        return ["0", ".", ".", ".", ".", "0", ".", "0", ".", "0", "0", "0"]
    differences = [danzi.lps_bp - atarva.lps_bp for atarva, danzi in locus.paired]
    absolute_differences = [abs(value) for value in differences]
    exact = sum(math.isclose(value, 0.0, abs_tol=1e-9) for value in differences)
    motif_agreement = sum(
        atarva.canonical_motif == danzi.canonical_motif for atarva, danzi in locus.paired
    )
    smaller = sum(value < -1e-9 for value in differences)
    equal = exact
    larger = sum(value > 1e-9 for value in differences)
    return [
        str(paired_n),
        _fraction(paired_n, locus.called_alleles),
        _format_number(float(np.mean(differences))),
        _format_number(float(np.median(differences))),
        _format_number(float(np.mean(absolute_differences))),
        str(exact),
        _fraction(exact, paired_n),
        str(motif_agreement),
        _fraction(motif_agreement, paired_n),
        str(smaller),
        str(equal),
        str(larger),
    ]


def _locus_row(locus: LocusMeasurements) -> list[str]:
    atarva_bp = [value.lps_bp for value in locus.atarva]
    atarva_native_repeats = [value.raw_repeats for value in locus.atarva]
    atarva_canonical_repeats = [value.canonical_repeats for value in locus.atarva]
    danzi_bp = [value.lps_bp for value in locus.danzi]
    danzi_raw_repeats = [value.raw_repeats for value in locus.danzi]
    danzi_canonical_repeats = [value.canonical_repeats for value in locus.danzi]
    return (
        [
            locus.chrom,
            str(locus.pos),
            str(locus.start),
            str(locus.end),
            locus.locus_id,
            locus.catalog_motif,
            str(len(locus.catalog_motif)),
            str(locus.ref_length),
            str(locus.total_samples),
            str(locus.called_samples),
            str(locus.called_alleles),
        ]
        + _summary(atarva_bp)
        + _summary(atarva_native_repeats)
        + _summary(atarva_canonical_repeats)
        + _summary(danzi_bp)
        + _summary(danzi_raw_repeats)
        + _summary(danzi_canonical_repeats)
        + [
            _motif_histogram([value.raw_motif for value in locus.atarva]),
            _motif_histogram([value.canonical_motif for value in locus.atarva]),
            _motif_histogram([value.raw_motif for value in locus.danzi]),
            _motif_histogram([value.canonical_motif for value in locus.danzi]),
            str(locus.called_alleles - len(locus.atarva)),
            _fraction(len(locus.atarva), locus.called_alleles),
            str(locus.called_alleles - len(locus.danzi)),
            _fraction(len(locus.danzi), locus.called_alleles),
        ]
        + _comparison_fields(locus)
    )


def _open_text(path: str) -> TextIO:
    if path.endswith(".gz") or path.endswith(".bgz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def _open_output(path: str) -> TextIO:
    if path.endswith(".gz") or path.endswith(".bgz"):
        return gzip.open(path, "wt", encoding="utf-8", newline="")
    return open(path, "w", encoding="utf-8", newline="")


def _read_header(handle: Iterable[str]) -> tuple[list[str], Iterable[tuple[int, list[str]]]]:
    iterator = enumerate(handle, 1)
    for line_number, line in iterator:
        if line.startswith("#CHROM"):
            header = line.rstrip("\r\n").split("\t")
            samples = header[9:]

            def records() -> Iterable[tuple[int, list[str]]]:
                for record_line_number, record_line in iterator:
                    if not record_line.strip() or record_line.startswith("#"):
                        continue
                    yield record_line_number, record_line.rstrip("\r\n").split("\t")

            return samples, records()
    raise ValueError("VCF #CHROM header was not found")


def _selected_sample_indexes(samples: Sequence[str], sample_file: Optional[str]) -> list[int]:
    if sample_file is None:
        return list(range(len(samples)))
    with open(sample_file, encoding="utf-8") as handle:
        requested = {line.strip() for line in handle if line.strip()}
    indexes = [index for index, sample in enumerate(samples) if sample in requested]
    if not indexes:
        raise ValueError(f"No samples from {sample_file} were found in the VCF")
    missing = sorted(requested - set(samples))
    if missing:
        _warn(f"{len(missing)} requested samples were absent from the VCF")
    return indexes


def run(args: argparse.Namespace) -> int:
    _validate_motif_size_bounds(args.min_motif_size, args.max_motif_size)
    started = time.time()
    processed = 0
    skipped_motif_size = 0
    with _open_text(args.vcf) as input_handle:
        samples, records = _read_header(input_handle)
        sample_indexes = _selected_sample_indexes(samples, args.samples)
        with _open_output(args.out) as output_handle:
            output_handle.write("\t".join(OUTPUT_COLUMNS) + "\n")
            for line_number, fields in records:
                try:
                    locus = _parse_locus(
                        fields,
                        line_number,
                        samples,
                        sample_indexes,
                        min_motif_size=args.min_motif_size,
                        max_motif_size=args.max_motif_size,
                    )
                except ValueError as error:
                    if args.skip_invalid:
                        _warn(str(error))
                        continue
                    raise
                if locus is None:
                    skipped_motif_size += 1
                    continue
                row = _locus_row(locus)
                if len(row) != len(OUTPUT_COLUMNS):
                    raise AssertionError(
                        f"internal output mismatch: {len(row)} values for {len(OUTPUT_COLUMNS)} columns"
                    )
                output_handle.write("\t".join(row) + "\n")
                processed += 1
                if args.progress_every and processed % args.progress_every == 0:
                    elapsed = max(time.time() - started, 1e-9)
                    print(
                        f"Processed {processed:,} loci ({processed / elapsed:,.1f} loci/s)",
                        file=sys.stderr,
                    )
                if args.numrecords is not None and processed >= args.numrecords:
                    break
    skip_note = (
        f" (skipped {skipped_motif_size:,} outside motif size bounds)"
        if skipped_motif_size
        else ""
    )
    print(
        f"Wrote {processed:,} loci{skip_note} for {len(sample_indexes):,} samples to {args.out}",
        file=sys.stderr,
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compare native ATaRVa FORMAT/LPM+LPS with Danzi sequence-derived LPS"
    )
    parser.add_argument("--vcf", required=True, help="Input merged ATaRVa VCF or VCF.gz")
    parser.add_argument(
        "--out", required=True, help="Output one-row-per-locus TSV; .gz/.bgz is compressed"
    )
    parser.add_argument("--samples", help="Optional file containing one VCF sample ID per line")
    parser.add_argument(
        "--min-motif-size",
        type=int,
        help="Minimum catalog motif length in bp (inclusive) for loci to include",
    )
    parser.add_argument(
        "--max-motif-size",
        type=int,
        help="Maximum catalog motif length in bp (inclusive) for loci to include",
    )
    parser.add_argument("--numrecords", type=int, help="Stop after this many successfully written loci")
    parser.add_argument(
        "--progress-every",
        type=int,
        default=100000,
        help="Report progress every N loci; use 0 to disable (default: 100000)",
    )
    parser.add_argument(
        "--skip-invalid",
        action="store_true",
        help="Warn and skip malformed/incompatible records instead of stopping",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    return run(build_parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
