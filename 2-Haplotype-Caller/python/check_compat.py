"""Check that BAMs or GVCFs, reference FASTA and region BED share one coordinate system on chrY.

Checks:
  * every listed path is absolute and every sample_id unique;
  * the contig exists in the FASTA index and the sequence dictionary;
  * BED intervals lie on that contig, within its length, sorted and non-overlapping;
  * BAM: the contig has the same length (and MD5 when both carry M5); exactly one read-group
    sample, equal to sample_id; indexed;
  * GVCF: the contig has the same length; exactly one sample, equal to sample_id; <NON_REF>
    and QUALapprox (ReblockGVCF -do-qual-approx) present; indexed.

Example:
    python check_compat.py --reference GRCh38.fna --contig chrY --region-bed accessible.bed \
        --bam-list meta/1-chrY-BAM-path.txt --output compat.tsv
    python check_compat.py --reference GRCh38.fna.gz --contig chrY --region-bed accessible.bed \
        --gvcf-list gvcf.tsv --output compat.tsv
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


def _check_bam(path: str, sample: str, contig: str, length: int, ref_md5: str | None) -> list[str]:
    issue = []
    with pysam.AlignmentFile(path, "rb") as af:
        hd = af.header.to_dict()
        sq = {s["SN"]: s for s in hd.get("SQ", [])}
        rg = {r.get("SM") for r in hd.get("RG", [])}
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
    return issue


def _check_gvcf(path: str, sample: str, contig: str, length: int) -> list[str]:
    issue = []
    with pysam.VariantFile(path) as vf:
        h = vf.header
        if contig not in h.contigs:
            issue.append(f"contig {contig} absent")
        elif h.contigs[contig].length != length:
            issue.append(f"length {h.contigs[contig].length} != {length}")
        if list(h.samples) != [sample]:
            issue.append(f"samples {list(h.samples)} != [{sample}]")
        if "NON_REF" not in h.alts:
            issue.append("not a GVCF (no <NON_REF>)")
        if "QUALapprox" not in h.info:
            issue.append("no QUALapprox: run ReblockGVCF -do-qual-approx")
        if not vf.index and not any(Path(path + x).exists() for x in (".tbi", ".csi")):
            issue.append("index missing")
    return issue


def run(reference: str, contig: str, region_bed: str, output: str,
        bam_list: str | None = None, gvcf_list: str | None = None) -> int:
    if (bam_list is None) == (gvcf_list is None):
        raise ValueError("give exactly one of bam_list or gvcf_list")
    fai = pysam.FastaFile(reference)
    if contig not in fai.references:
        raise ValueError(f"{reference}: contig {contig} not found")
    length = fai.get_reference_length(contig)
    base = reference[:-3] if reference.endswith(".gz") else reference
    ref_md5 = _dict_md5(Path(base).with_suffix(".dict"), contig)
    n, bp = _check_bed(region_bed, contig, length)
    log.info("reference %s:%d; BED %d intervals, %d bp", contig, length, n, bp)

    kind = "BAM" if bam_list else "GVCF"
    with open(bam_list or gvcf_list) as fh:
        samples = [line.rstrip("\n").split("\t")[:2] for line in fh if line.strip()]
    relative = [p for _, p in samples if not Path(p).is_absolute()]
    if relative:
        raise ValueError(f"{bam_list or gvcf_list}: paths must be absolute, e.g. {relative[0]}")
    if len({s for s, _ in samples}) != len(samples):
        raise ValueError(f"{bam_list or gvcf_list}: duplicated sample_id")
    rows, n_fail = [], 0
    for sample, path in samples:
        try:
            issue = (_check_bam(path, sample, contig, length, ref_md5) if bam_list
                     else _check_gvcf(path, sample, contig, length))
        except (OSError, ValueError) as e:
            issue = [f"cannot open: {e}"]
        n_fail += bool(issue)
        rows.append({"sample_id": sample, "path": path, "status": "FAIL" if issue else "PASS",
                     "issue": "; ".join(issue)})
        if issue:
            log.error("%s: %s", sample, "; ".join(issue))
    with open(output, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["sample_id", "path", "status", "issue"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    log.info("%d/%d %s compatible", len(rows) - n_fail, len(rows), kind)
    return 1 if n_fail else 0


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", required=True, help="FASTA (plain or bgzip with .gzi) with .fai and .dict")
    p.add_argument("--contig", required=True)
    p.add_argument("--region-bed", required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--bam-list", help="TSV: sample_id, bam_path")
    g.add_argument("--gvcf-list", help="TSV: sample_id, gvcf_path (reblocked with -do-qual-approx)")
    p.add_argument("--output", required=True, help="per-file report TSV")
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
