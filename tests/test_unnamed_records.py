"""Unavailable QNAME does not assert common ancestry of unpaired records."""
import gzip
from pathlib import Path

import pytest

import solvus
from sequencer import sample, write

pysam = pytest.importorskip("pysam")


def unpaired(path, library, mixed):
    named, erased = path + '.named.bam', path + '.erased.bam'
    with pysam.AlignmentFile(path, 'rb') as src, pysam.AlignmentFile(named, 'wb', template=src) as a, \
            pysam.AlignmentFile(erased, 'wb', template=src) as b:
        for i, read in enumerate(src):
            read.flag &= 16
            read.next_reference_id = read.next_reference_start = -1
            read.template_length = 0
            read.query_name = f'{library}{i}'
            a.write(read)
            if not mixed or i % 2:
                read.query_name = '*'
            b.write(read)
    pysam.index(named)
    pysam.index(erased)
    return named, erased


def rows(tumor, normal, ref, out):
    solvus.call_somatic(tumor, ref, str(out), normal_bam=normal, threads=2)
    with gzip.open(out / 'somatic.vcf.gz', 'rt') as f:
        return [line.rstrip().split('\t') for line in f if not line.startswith('#')]


@pytest.mark.parametrize('mixed', [False, True])
def test_missing_name_does_not_merge_unpaired_records(tmp_path: Path, mixed):
    s = sample(29, size=28_000, depth=(64, 48), snvs=6, gaps=5, read=151, share=0.4, repeats=0)
    t, n, f = write(s, tmp_path)
    named_t, absent_t = unpaired(t, 't', mixed)
    named_n, absent_n = unpaired(n, 'n', mixed)
    expected = rows(named_t, named_n, f, tmp_path / 'named')
    found = {(int(r[1]), r[3], r[4]) for r in expected if r[6] == 'PASS'}
    assert {len(r) == len(a) for _, r, a in found & s.truth} == {True, False}
    assert rows(absent_t, absent_n, f, tmp_path / 'anonymous') == expected
