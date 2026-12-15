"""Lift a single-contig BED between builds through ungapped chain blocks, with QC.

Every source interval is intersected with the gap-free alignment blocks of a UCSC chain, so
each lifted piece is an exact 1:1 coordinate translation. A piece is kept only if
  * it lies in one block (bases covered by several chains are ambiguous and dropped),
  * lifting it back with the reverse chain returns the source coordinates exactly,
  * the source and target reference sequences agree at >= `min_identity` of bases.
The run fails when the kept fraction of source bases is below `min_lifted_fraction`.

Example:
    python liftover_bed.py --source poznik.grch37.bed --chain hg19ToHg38.chrY.chain \
        --reverse-chain hg38ToHg19.chrY.chain --chain-contig chrY \
        --source-ref hs37d5.fa --source-contig Y --target-ref GRCh38.fna --target-contig chrY \
        --output-bed accessible.lifted.bed --output-qc liftover_qc.tsv
"""
import argparse
import bisect
import csv
import logging

import pysam

log = logging.getLogger(__name__)

QC_FIELDS = ["name", "src_start", "src_end", "src_bp", "lifted_bp", "pieces",
             "dropped_gap_bp", "dropped_ambiguous_bp", "dropped_roundtrip_bp", "dropped_identity_bp",
             "identity"]


class Chain:
    """Ungapped '+'-strand blocks of chains from `contig` to `contig`, indexed by source start."""

    def __init__(self, path: str, contig: str):
        blocks = []
        with open(path) as fh:
            keep = False
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    keep = f[2] == contig and f[7] == contig and f[4] == "+" and f[9] == "+"
                    t, q = int(f[5]), int(f[10])
                    continue
                if not keep:
                    continue
                size = int(f[0])
                blocks.append((t, t + size, q))
                if len(f) == 3:
                    t, q = t + size + int(f[1]), q + size + int(f[2])
        self.blocks = sorted(blocks)
        self.starts = [b[0] for b in self.blocks]

    def lift(self, s: int, e: int) -> list[tuple[int, int, int, int]]:
        """Pieces (src_start, src_end, dst_start, dst_end) of [s, e) inside blocks."""
        out = []
        i = max(bisect.bisect_right(self.starts, s) - 1, 0)
        for ts, te, qs in self.blocks[i:]:
            if ts >= e:
                break
            a, b = max(s, ts), min(e, te)
            if a < b:
                out.append((a, b, qs + a - ts, qs + b - ts))
        return out


def _covered_twice(pieces: list[tuple[int, int, int, int]]) -> set[int]:
    """Indices of pieces whose source range overlaps another piece."""
    bad = set()
    order = sorted(range(len(pieces)), key=lambda k: pieces[k][0])
    for x, y in zip(order, order[1:]):
        if pieces[y][0] < pieces[x][1]:
            bad.update((x, y))
    return bad


def _identity(a: str, b: str) -> float:
    a, b = a.upper(), b.upper()
    return sum(x == y and x != "N" for x, y in zip(a, b)) / len(a)


def run(source: str, chain: str, reverse_chain: str, chain_contig: str, source_ref: str,
        source_contig: str, target_ref: str, target_contig: str, output_bed: str, output_qc: str,
        min_identity: float = 0.999, min_lifted_fraction: float = 0.99) -> int:
    fwd, rev = Chain(chain, chain_contig), Chain(reverse_chain, chain_contig)
    qc, kept = [], []
    with open(source) as fh, pysam.FastaFile(source_ref) as fa_s, pysam.FastaFile(target_ref) as fa_t:
        for line in fh:
            c, s, e, name = line.rstrip("\n").split("\t")[:4]
            s, e = int(s), int(e)
            pieces = fwd.lift(s, e)
            amb = _covered_twice(pieces)
            row = dict.fromkeys(QC_FIELDS, 0)
            row.update(name=name, src_start=s, src_end=e, src_bp=e - s)
            row["dropped_gap_bp"] = (e - s) - sum(b - a for a, b, _, _ in pieces)
            match = total = 0
            for k, (a, b, qa, qb) in enumerate(pieces):
                n = b - a
                if k in amb:
                    row["dropped_ambiguous_bp"] += n
                    continue
                if rev.lift(qa, qb) != [(qa, qb, a, b)]:
                    row["dropped_roundtrip_bp"] += n
                    continue
                ident = _identity(fa_s.fetch(source_contig, a, b), fa_t.fetch(target_contig, qa, qb))
                if ident < min_identity:
                    row["dropped_identity_bp"] += n
                    continue
                kept.append((qa, qb))
                row["lifted_bp"] += n
                row["pieces"] += 1
                match += ident * n
                total += n
            row["identity"] = f"{match / total:.6f}" if total else ""
            qc.append(row)
    src_bp = sum(r["src_bp"] for r in qc)
    lifted_bp = sum(r["lifted_bp"] for r in qc)
    with open(output_bed, "w") as fh:
        for qa, qb in sorted(kept):
            fh.write(f"{target_contig}\t{qa}\t{qb}\n")
    with open(output_qc, "w", newline="") as fh:
        w = csv.DictWriter(fh, QC_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(qc)
    frac = lifted_bp / src_bp
    log.info("lifted %d / %d bp (%.4f) in %d pieces from %d intervals", lifted_bp, src_bp, frac, len(kept), len(qc))
    for key in QC_FIELDS[6:10]:
        log.info("%s: %d", key, sum(r[key] for r in qc))
    if frac < min_lifted_fraction:
        log.error("lifted fraction %.4f < %.4f", frac, min_lifted_fraction)
        return 1
    return 0


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source", required=True, help="named source BED (contig, start, end, name)")
    p.add_argument("--chain", required=True, help="source → target chain (uncompressed)")
    p.add_argument("--reverse-chain", required=True, help="target → source chain (uncompressed)")
    p.add_argument("--chain-contig", required=True, help="contig name used in the chains")
    p.add_argument("--source-ref", required=True)
    p.add_argument("--source-contig", required=True)
    p.add_argument("--target-ref", required=True)
    p.add_argument("--target-contig", required=True)
    p.add_argument("--output-bed", required=True)
    p.add_argument("--output-qc", required=True, help="per-interval QC TSV")
    p.add_argument("--min-identity", type=float, default=0.999)
    p.add_argument("--min-lifted-fraction", type=float, default=0.99)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
