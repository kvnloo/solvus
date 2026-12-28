"""Sites between normal read clusters have no base evidence."""
from pathlib import Path
import shutil
import subprocess

import pytest

pysam = pytest.importorskip('pysam')


MEASURE = r"""
#include <iostream>
#include "solvus_core/bam_scanner.hpp"

int main(int argc, char** argv) {
    using namespace solvus;
    if (argc != 4) return 1;
    ThreadHandles h;
    ScanIndices index;
    h.open(argv[1], argv[2], argv[3], index);
    ChunkOut out;
    CalStats stats;
    DeferredChunk events;
    process_chunk(h, {"example", 0, 52000, 0}, ChannelModel{}, nullptr, true, out, &stats, &events);
    for (size_t i = 0; i < h.sc.is_germ_alt.size(); ++i) {
        int base = h.sc.is_germ_alt[i];
        if (base < 4) std::cout << i << ' ' << "ACGT"[base] << '\n';
    }
}
"""


def alignment(path, clusters):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': 52000}]}
    with pysam.AlignmentFile(path, 'wb', header=header) as bam:
        for start, alt in clusters:
            for i in range(24):
                a = pysam.AlignedSegment(bam.header)
                a.query_name = f'{path.stem}_{start}_{i}'
                a.reference_id = 0
                a.reference_start = start
                a.mapping_quality = 60
                a.cigarstring = '144M'
                a.flag = 16 * (i % 2)
                a.query_sequence = alt if i < 8 else 'A' * 144
                a.query_qualities = [36] * 144
                bam.write(a)
    pysam.index(str(path))


def test_normal_markers_do_not_repeat_across_a_gap(tmp_path):
    cxx = shutil.which('g++')
    pkg = shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    root = Path(__file__).resolve().parents[1]
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    source = tmp_path / 'markers.cpp'
    source.write_text(MEASURE)
    exe = tmp_path / 'markers'
    subprocess.run([cxx, '-std=c++20', '-O2', '-DSOLVUS_HAVE_HTSLIB=1', '-I', str(root / 'src'),
                    str(source), *flags, '-o', str(exe)], check=True)
    ref = tmp_path / 'seq.fa'
    ref.write_text('>example\n' + 'A' * 52000 + '\n')
    pysam.faidx(str(ref))
    tumour = tmp_path / 'tumour.bam'
    normal = tmp_path / 'normal.bam'
    second = 16436
    alignment(tumour, [(second, 'A' * 144)])
    alignment(normal, [(0, 'A' * 8 + 'C' + 'A' * 135), (second, 'A' * 68 + 'G' + 'A' * 75)])
    output = subprocess.check_output([str(exe), str(tumour), str(normal), str(ref)], text=True)
    calls = [(int(pos), allele) for pos, allele in (line.split() for line in output.splitlines())]
    # Each cluster has one alternate base on eight of the 24 reads.
    assert calls == [(8, 'C'), (second + 68, 'G')]
