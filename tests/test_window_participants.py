"""A buffered future alignment must not supply the present window's evidence."""
from pathlib import Path
import random
import shutil
import subprocess

import pytest

pysam = pytest.importorskip('pysam')


VIEW = r"""
#include <iostream>
#include <map>
#include "solvus_core/noise_reads.hpp"

int main(int argc, char** argv) {
    using namespace solvus::noise;
    if (argc != 4) return 1;
    Alignments files[2] = {Alignments(argv[1], argv[3]), Alignments(argv[2], argv[3])};
    Worker w(argv[1], argv[2], argv[3], files);
    const std::vector<Interval> iv{{"example", 0, 1500}};
    w.go(iv, 0, iv.size(), [&](const Interval& span) {
        std::map<uint64_t, Abundance> by_read;
        for (size_t l = 0; l < 2; ++l)
            for (const auto& r : w.reads[l].reads)
                for (uint32_t i = r.entire[0]; i < r.entire[1]; ++i)
                    ++by_read[w.reads[l].gaps[i].key()][l];
        size_t singles = 0, wrong = 0;
        for (const auto& [key, count] : by_read) {
            singles += count[0] + count[1] == 1;
            wrong += w.live.seen.at(key) != count;
        }
        for (const auto& [key, count] : w.live.seen)
            if (!by_read.contains(key)) wrong += count[0] + count[1] != 0;
        std::cout << span.start << ' ' << span.end << ' ' << singles << ' ' << w.live.singles << ' ' << wrong << '\n';
    });
}
"""


def _alignments(path, dna, spec):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': len(dna)}]}
    with pysam.AlignmentFile(path, 'wb', header=header) as bam:
        for i, (start, size, insert) in enumerate(spec):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f'{path.stem}_{i}'
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.flag = 0
            seq = dna[start:start+size]
            if insert:
                offset = insert - start
                seq = seq[:offset] + 'A' + seq[offset:]
                read.cigarstring = f'{offset}M1I{size-offset}M'
            else:
                read.cigarstring = f'{size}M'
            read.query_sequence = seq
            read.query_qualities = [36] * len(seq)
            bam.write(read)
    pysam.index(str(path))


def test_window_occurrences_only_include_participating_reads(tmp_path):
    cxx = shutil.which('g++')
    pkg = shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    root = Path(__file__).resolve().parents[1]
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    source = tmp_path / 'view.cpp'
    source.write_text(VIEW)
    exe = tmp_path / 'view'
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags, '-o', str(exe)], check=True)
    dna = ''.join(random.Random(318).choices('ACGT', k=1500))
    ref = tmp_path / 'seq.fa'
    ref.write_text('>example\n' + dna + '\n')
    pysam.faidx(str(ref))
    tumour = tmp_path / 'tumour.bam'
    normal = tmp_path / 'normal.bam'
    # The second stream ends this joint window earlier than the first stream.
    # The first stream has already decoded two reads starting at the boundary.
    _alignments(tumour, dna, [(300, 350, None), (500, 150, 503), (500, 150, 504)])
    _alignments(normal, dna, [(0, 450, None)] * 4500 + [(500, 150, 504)])
    rows = subprocess.check_output([str(exe), str(tumour), str(normal), str(ref)], text=True)
    assert [list(map(int, line.split())) for line in rows.splitlines()] == [
        [0, 500, 0, 0, 0], [500, 1500, 1, 1, 0]
    ]
