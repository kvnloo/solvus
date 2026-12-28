"""Changing a BAM's unused sequence bits must not regroup coincident molecules."""
from pathlib import Path
import shutil
import struct
import subprocess

import pytest

pysam = pytest.importorskip('pysam')


GROUPS = r"""
#include <iostream>
#include "solvus_core/noise_reads.hpp"

int main(int argc, char** argv) {
    using namespace solvus::noise;
    if (argc != 4) return 1;
    Alignments files[2] = {Alignments(argv[1], argv[3]), Alignments(argv[2], argv[3])};
    Worker worker(argv[1], argv[2], argv[3], files);
    const std::vector<Interval> iv{{"example", 0, 256}};
    worker.go(iv, 0, iv.size(), [&](const Interval&) {
        for (auto& pile : worker.reads) {
            // Equal odds that two co-located fragments are separate molecules.
            const auto m = molecules_of(pile, (density_reach() + 1.0) / pile.reads.size());
            for (size_t i = 0; i < m.size(); ++i) {
                for (int j = m.first[i]; j < m.first[i+1]; ++j)
                    std::cout << m.fragments[j].a->name << ' ';
                std::cout << '\n';
            }
            std::cout << '\n';
        }
    });
}
"""


def _other_padding(path, other):
    with pysam.BGZFile(str(path), 'rb') as f:
        src = bytearray(f.read())
    def integer(at):
        return struct.unpack_from('<i', src, at)[0]
    at = 8 + integer(4)
    count = integer(at)
    at += 4
    for _ in range(count):
        at += 8 + integer(at)
    while at < len(src):
        n = integer(at + 20)
        if n % 2:
            start = at + 36 + src[at + 12] + 4 * (integer(at + 16) & 65535)
            src[start + n // 2] ^= 15
        at += 4 + integer(at)
    assert at == len(src)
    with pysam.BGZFile(str(other), 'wb') as g:
        g.write(bytes(src))


@pytest.mark.parametrize('n', [150, 151])
def test_padding_does_not_change_molecules(tmp_path, n):
    cxx = shutil.which('g++')
    pkg = shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    root = Path(__file__).resolve().parents[1]
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    source = tmp_path / 'groups.cpp'
    source.write_text(GROUPS)
    exe = tmp_path / 'groups'
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags, '-o', str(exe)], check=True)
    dna = 'CTGA' * 64
    ref = tmp_path / 'seq.fa'
    ref.write_text('>example\n' + dna + '\n')
    pysam.faidx(str(ref))
    a, b = tmp_path / 'a.bam', tmp_path / 'b.bam'
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': len(dna)}]}
    with pysam.AlignmentFile(a, 'wb', header=header) as f:
        for i in range(15):
            r = pysam.AlignedSegment(f.header)
            r.query_name = f'read{i}'
            r.flag = r.reference_id = 0
            r.reference_start = 40
            r.mapping_quality = 60
            r.cigarstring = f'{n}M'
            r.query_sequence = dna[40:40+n]
            r.query_qualities = [24 + i] * n
            f.write(r)
    _other_padding(a, b)
    for p in (a, b):
        pysam.index(str(p))
    with pysam.AlignmentFile(a) as f, pysam.AlignmentFile(b) as g:
        assert [x.to_string() for x in f] == [x.to_string() for x in g]
    first, second = subprocess.check_output([str(exe), str(a), str(b), str(ref)], text=True).strip().split('\n\n')
    def groups(section):
        return sorted(sorted(row.split()) for row in section.splitlines())
    assert sorted(sum(groups(first), [])) == sorted(sum(groups(second), []))
    assert groups(first) == groups(second)
