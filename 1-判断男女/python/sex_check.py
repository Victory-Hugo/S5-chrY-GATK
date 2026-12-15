"""Infer genetic sex from `samtools idxstats` output.

Read density (mapped reads / contig length) of X and Y (chrX/chrY or X/Y naming) is normalised by the
autosomal density. Y/A decides the call; X/A is reported for QC.

Example:
    python sex_check.py --idxstats-dir temp/1-sex-check/idxstats --bam-list meta/1-BAM-path.txt \
        --output qc.tsv --male-min-y 0.05 --female-max-y 0.02
"""
import argparse
import csv
import logging
import re
from pathlib import Path

log = logging.getLogger(__name__)

FIELDS = ["sample_id", "bam_path", "y_contig", "autosome_reads", "chrX_reads", "chrY_reads",
          "unmapped_reads", "X_A_ratio", "Y_A_ratio", "sex"]


def _read_list(bam_list: str) -> list[tuple[str, str]]:
    rows = []
    with open(bam_list) as fh:
        for line in fh:
            if line.strip():
                sample, bam = line.rstrip("\n").split("\t")[:2]
                if not Path(bam).is_absolute():
                    raise ValueError(f"{bam_list}: BAM path must be absolute: {bam}")
                rows.append((sample, bam))
    if not rows:
        raise ValueError(f"empty BAM list: {bam_list}")
    return rows


def _summarise(path: Path, x_re: re.Pattern, y_re: re.Pattern, autosome: re.Pattern) -> dict:
    a_reads = a_len = x_reads = y_reads = unmapped = 0
    x_len = y_len = y_name = None
    with open(path) as fh:
        for line in fh:
            name, length, mapped, unm = line.split("\t")
            length, mapped = int(length), int(mapped)
            unmapped += int(unm)
            if x_re.match(name):
                x_reads, x_len = mapped, length
            elif y_re.match(name):
                y_reads, y_len, y_name = mapped, length, name
            elif autosome.match(name):
                a_reads += mapped
                a_len += length
    if not (a_reads and x_len and y_len):
        raise ValueError(f"{path}: missing autosomes, X or Y contig")
    a_dens = a_reads / a_len
    return {"y_contig": y_name, "autosome_reads": a_reads, "chrX_reads": x_reads, "chrY_reads": y_reads,
            "unmapped_reads": unmapped,
            "X_A_ratio": x_reads / x_len / a_dens, "Y_A_ratio": y_reads / y_len / a_dens}


def run(idxstats_dir: str, bam_list: str, output: str, x_regex: str = r"^(chr)?X$",
        y_regex: str = r"^(chr)?Y$", autosome_regex: str = r"^(chr)?([1-9]|1[0-9]|2[0-2])$",
        male_min_y: float = 0.05, female_max_y: float = 0.02) -> list[dict]:
    autosome, x_re, y_re = re.compile(autosome_regex), re.compile(x_regex), re.compile(y_regex)
    records = []
    for sample, bam in _read_list(bam_list):
        rec = {"sample_id": sample, "bam_path": bam,
               **_summarise(Path(idxstats_dir) / f"{sample}.idxstats.tsv", x_re, y_re, autosome)}
        y = rec["Y_A_ratio"]
        rec["sex"] = "male" if y >= male_min_y else "female" if y <= female_max_y else "ambiguous"
        records.append(rec)
        log.info("%s\tY/A=%.4f\t%s", sample, y, rec["sex"])
    with open(output, "w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    return records


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--idxstats-dir", required=True, help="directory of <sample>.idxstats.tsv")
    p.add_argument("--bam-list", required=True, help="TSV: sample_id, bam_path")
    p.add_argument("--output", required=True, help="QC TSV")
    p.add_argument("--x-regex", default=r"^(chr)?X$")
    p.add_argument("--y-regex", default=r"^(chr)?Y$")
    p.add_argument("--autosome-regex", default=r"^(chr)?([1-9]|1[0-9]|2[0-2])$")
    p.add_argument("--male-min-y", type=float, default=0.05)
    p.add_argument("--female-max-y", type=float, default=0.02)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    run(**vars(build_parser().parse_args(argv)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
