"""Check that BAMs, reference FASTA and region BED share one coordinate system on chrY.

Checks:
  * the contig exists in the FASTA index and the sequence dictionary;
  * BED intervals lie on that contig, within its length, sorted and non-overlapping;
  * every BAM has the contig with the same length (and the same MD5 when both carry M5);
  * every BAM has exactly one read-group sample, equal to its sample_id.

Example:
    python check_compat.py --reference GRCh38.fna --contig chrY --region-bed accessible.bed \
        --bam-list meta/1-chrY-BAM-path.txt --output compat.tsv
"""
import argparse
import csv
import logging
from pathlib import Path

import pysam

log = logging.getLogger(__name__)


def _dict_md5(dict_path: Path, contig: str) -> str | None:
    with open(dict_path) as fh:
        for line in fh:
            f = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:] if ":" in x)
            if line.startswith("@SQ") and f.get("SN") == contig:
                return f.get("M5")
    raise ValueError(f"{dict_path}: contig {contig} not in sequence dictionary")


def _check_bed(bed: str, contig: str, length: int) -> tuple[int, int]:
    n = bp = 0
    prev_end = -1
    with open(bed) as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c, s, e = line.split("\t")[:3]
            s, e = int(s), int(e)
            if c != contig:
                raise ValueError(f"{bed}:{i}: contig {c} != {contig}")
            if not 0 <= s < e <= length:
                raise ValueError(f"{bed}:{i}: interval {s}-{e} outside 0-{length}")
            if s < prev_end:
                raise ValueError(f"{bed}:{i}: unsorted or overlapping interval")
            prev_end, n, bp = e, n + 1, bp + e - s
    if not n:
        raise ValueError(f"{bed}: no intervals")
    return n, bp


def run(reference: str, contig: str, region_bed: str, bam_list: str, output: str) -> int:
    fai = pysam.FastaFile(reference)
    if contig not in fai.references:
        raise ValueError(f"{reference}: contig {contig} not found")
    length = fai.get_reference_length(contig)
    base = reference[:-3] if reference.endswith(".gz") else reference
    ref_md5 = _dict_md5(Path(base).with_suffix(".dict"), contig)
    n, bp = _check_bed(region_bed, contig, length)
    log.info("reference %s:%d; BED %d intervals, %d bp", contig, length, n, bp)

    rows, n_fail = [], 0
    with open(bam_list) as fh:
        samples = [line.rstrip("\n").split("\t")[:2] for line in fh if line.strip()]
    for sample, bam in samples:
        issue = []
        with pysam.AlignmentFile(bam, "rb") as af:
            sq = {s["SN"]: s for s in af.header.to_dict().get("SQ", [])}
            rg = {r.get("SM") for r in af.header.to_dict().get("RG", [])}
            if contig not in sq:
                issue.append(f"contig {contig} absent")
            else:
                if sq[contig]["LN"] != length:
                    issue.append(f"length {sq[contig]['LN']} != {length}")
                if ref_md5 and sq[contig].get("M5") and sq[contig]["M5"] != ref_md5:
                    issue.append("MD5 differs")
            if rg != {sample}:
                issue.append(f"read-group SM {sorted(x for x in rg if x) or 'missing'} != {sample}")
            if not af.has_index():
                issue.append("index missing")
        n_fail += bool(issue)
        rows.append({"sample_id": sample, "bam_path": bam, "status": "FAIL" if issue else "PASS",
                     "issue": "; ".join(issue)})
        if issue:
            log.error("%s: %s", sample, "; ".join(issue))
    with open(output, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["sample_id", "bam_path", "status", "issue"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    log.info("%d/%d BAM compatible", len(rows) - n_fail, len(rows))
    return 1 if n_fail else 0


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", required=True, help="FASTA (plain or bgzip with .gzi) with .fai and .dict")
    p.add_argument("--contig", required=True)
    p.add_argument("--region-bed", required=True)
    p.add_argument("--bam-list", required=True, help="TSV: sample_id, bam_path")
    p.add_argument("--output", required=True, help="per-BAM report TSV")
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        return run(**vars(build_parser().parse_args(argv)))
    except ValueError as e:
        log.error("%s", e)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
