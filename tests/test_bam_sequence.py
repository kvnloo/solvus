"""A literal and an '=' in BAM SEQ can be two spellings of the same base."""
import gzip
from pathlib import Path

import pytest

import solvus
from sequencer import sample, write

pysam = pytest.importorskip("pysam")


def _compress_matches(path, ref, mixed):
    dst = path + ".equal.bam"
    changed = 0
    with pysam.AlignmentFile(path, "rb") as src, pysam.AlignmentFile(dst, "wb", template=src) as out:
        for read in src:
            text = list(read.query_sequence)
            qual = read.query_qualities
            for q, p in read.get_aligned_pairs(matches_only=True):
                if text[q] == ref[p] and not (mixed and q % 2):
                    text[q] = "="
                    changed += 1
            read.query_sequence = "".join(text)
            read.query_qualities = qual
            out.write(read)
    assert changed
    pysam.index(dst)
    return dst


def _rows(tumor, normal, ref, out):
    solvus.call_somatic(tumor, ref, str(out), normal_bam=normal, threads=2)
    with gzip.open(out / "somatic.vcf.gz", "rt") as vcf:
        return [r.rstrip().split("\t") for r in vcf if not r.startswith("#")]


@pytest.mark.parametrize("mixed", [False, True])
def test_reference_matches_in_seq(tmp_path: Path, mixed):
    s = sample(29, size=28_000, depth=(64, 48), snvs=6, gaps=5, read=151, share=0.40, repeats=0)
    t, n, f = write(s, tmp_path)
    literal = _rows(t, n, f, tmp_path / "literal")
    found = {(int(row[1]), row[3], row[4]) for row in literal if row[6] == "PASS"}
    # Require a positive comparison in both the substitution and indel readers.
    assert {len(r) == len(a) for _, r, a in found & s.truth} == {True, False}
    t = _compress_matches(t, s.ref, mixed)
    n = _compress_matches(n, s.ref, mixed)
    assert _rows(t, n, f, tmp_path / "equivalent") == literal
