"""Read pairs of one window of a coordinate-sorted alignment file (#39).

Run as `samtools view [-T REF] FILE CHROM:START- | python3 -I cram_pairs.py
PAIRS START OUT_1.fastq OUT_2.fastq` (illumina_sample_cram.sh). The
records are a coordinate-sorted stream of one window of a run submitted
as aligned reads (HGDP's lane CRAMs, whose ENA FASTQ are in coordinate
order, so the first reads of the FASTQ are the start of chr1). The pairs
of the window are its read names in the order of their first primary
record at or after START (reads that begin before the window are left
out); the first ceil(1.1 PAIRS) are registered, the stream is read on
until the last registered pair is LOOKAHEAD bases behind, and the first
PAIRS registered pairs whose two primary records were both seen are
appended to OUT_1 and OUT_2 in sequencing orientation (a record with flag
0x10 is reverse-complemented, its qualities reversed), named NAME/1 and
NAME/2. So the sample is the window's pairs in position order, whatever
their insert size; pairs whose mates are on different chromosomes or far
apart, and pairs with both mates unmapped (at the end of the file), are not
in it. Secondary and supplementary records (0x900) are skipped. Pairs that
failed the instrument's chastity filter (0x200, which Sanger's pipeline
keeps in its CRAMs) are left out, as bcl2fastq leaves them out of a run's
FASTQ by default; duplicates (0x400) are kept, as they are sequenced reads.

Writes one tab-separated line to stdout: pairs written, pairs registered,
registered pairs incomplete, QC-failed pairs left out (seen at or after
START before the last registered pair), duplicate-flagged pairs written,
and the position of the first registered pair (0 for none). When fewer
than PAIRS pairs were written it exits 4 if the stream ended before the
lookahead was read (a dropped connection, or the end of the chromosome),
else 3 (a window whose pairs are too often split: satellites, the edges of
gaps).
"""

import math
import sys

LOOKAHEAD = 10000
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main(argv):
    if len(argv) != 5:
        raise SystemExit(__doc__)
    want, start = int(argv[1]), int(argv[2])
    limit = math.ceil(1.1 * want)
    pending = {}  # name -> [read 1, read 2] records (seq, qual, flag)
    order = []
    failed = set()  # QC-failed names left out
    last = None
    first = 0
    ended = True
    for line in sys.stdin:
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x900:
            continue
        pos = int(f[3])
        name = f[0]
        if last is not None and pos > last + LOOKAHEAD:
            ended = False
            break
        rec = pending.get(name)
        if rec is None:
            if len(order) >= limit or pos < start or name in failed:
                continue
            if flag & 0x200:
                failed.add(name)
                continue
            rec = pending[name] = [None, None]
            if not order:
                first = pos
            order.append(name)
            if len(order) == limit:
                last = pos
        seq, qual = f[9], f[10]
        if "H" in f[5] or len(seq) != len(qual) or seq == "*":
            rec.append("bad")
            continue
        if flag & 0x10:
            seq, qual = seq.translate(COMP)[::-1], qual[::-1]
        rec[0 if flag & 0x40 else 1] = (seq, qual, flag)
    out = [n for n in order if pending[n][0] and pending[n][1] and len(pending[n]) == 2][:want]
    for n in out:
        if (pending[n][0][2] | pending[n][1][2]) & 0x200:
            raise SystemExit(f"{n}: one mate failed the chastity filter, the other not")
    qcfail = len(failed)
    dup = sum(1 for n in out if (pending[n][0][2] | pending[n][1][2]) & 0x400)
    with open(argv[3], "a", encoding="ascii") as o1, open(argv[4], "a", encoding="ascii") as o2:
        for n in out:
            for o, (seq, qual, _), m in ((o1, pending[n][0], 1), (o2, pending[n][1], 2)):
                o.write(f"@{n}/{m}\n{seq}\n+\n{qual}\n")
    incomplete = len(order) - sum(1 for n in order if pending[n][0] and pending[n][1])
    print(f"{len(out)}\t{len(order)}\t{incomplete}\t{qcfail}\t{dup}\t{first}")
    if len(out) < want:
        sys.exit(4 if ended else 3)


if __name__ == "__main__":
    main(sys.argv)
