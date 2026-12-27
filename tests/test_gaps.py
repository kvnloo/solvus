"""Gaps told by one model: what a molecule shows if its copy carries an allele, and what else can look like a new one."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from sequencer import Edit, sample
from test_v090 import calls, passed


def with_gap(s, at: int, out: int, molecules: int) -> int:
    """the first of the tumour's molecules that hold the place well inside a read lose `out` bases there; how many could"""
    could = [m for m in s.molecules if m.library == 0 and not m.edits and not m.errors and m.start + 30 < at and at + out + 30 < m.start + 150]
    for m in could[:molecules]:
        m.edits.append(Edit(at, out, ""))
    return len(could)


def test_two_molecules_cannot_be_a_change_on_all_copies_of_a_chromosome_that_is_lost(tmp_path):
    """The tumour has lost one copy: a few molecules of it are left, from normal cells. Two molecules in hundreds with the same
    long deletion would fit a change on every one of these, but no tumour cell has them"""
    s = sample(31, size=60_000, depth=(500, 200), repeats=40, snvs=6, gaps=6, share=0.5, error=2e-4, kept=(0.004, 1.0))
    places = [at for at in range(5_000, 55_000, 2_500) if with_gap(s, at, 24, 0) >= 20]
    for at in places:
        with_gap(s, at, 24, 2)
    found = passed(calls(s, tmp_path))
    assert len(places) >= 5
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 10


def test_what_the_normal_has_lost_is_not_new_in_the_tumour(tmp_path):
    """Inherited gaps stand on both copies; the normal has lost one of these, the tumour has both"""
    s = sample(32, size=300_000, repeats=100, het=2e-3, kept=(1.0, 0.02))
    assert not passed(calls(s, tmp_path))


def test_wide_sums_equal_plain_ones(tmp_path):
    gxx = shutil.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    source = tmp_path / "sums.cpp"
    source.write_text(r"""
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include "solvus_core/gap_model.hpp"
int main() {
    using namespace solvus::gap;
    std::mt19937_64 random(5);
    std::uniform_real_distribution<float> u(0.f, 1.f);
    double worst = 0;
    for (int groups : {0, 1, 15, 16, 17, 40, 333}) {
        std::vector<float> p(static_cast<size_t>(groups)), q(p), n(p);
        for (size_t i = 0; i < p.size(); ++i) {
            p[i] = std::pow(10.f, -8 * u(random));
            q[i] = u(random) - p[i];
            n[i] = std::floor(1 + 5 * u(random));
        }
        double plain = 0;
        std::vector<double> by(kShares, 0.);
        for (size_t i = 0; i < p.size(); ++i) {
            plain += n[i] * std::log(static_cast<double>(p[i]));
            for (size_t k = 0; k < kShares; ++k) by[k] += n[i] * std::log(static_cast<double>(p[i]) + kShare[k] * q[i]);
        }
        worst = std::max(worst, std::fabs(add_up(p.data(), n.data(), groups) - plain) / (1 + std::fabs(plain)));
        const ByShare x = add_up(p.data(), q.data(), n.data(), groups);
        for (size_t k = 0; k < kShares; ++k)
            if (x.at[k] > 1e-20) worst = std::max(worst, std::fabs(x.peak + std::log(x.at[k]) - by[k]) / (1 + std::fabs(by[k])));
    }
    std::printf("worst relative difference %.2e\n", worst);
    return worst < 1e-5 ? 0 : 1;
}
""")
    program = tmp_path / "sums"
    include = [f"-I{Path(__file__).resolve().parents[1] / 'src'}"]
    cand_inc = []
    if "CONDA_PREFIX" in os.environ:
        cand_inc.append(Path(os.environ["CONDA_PREFIX"]) / "include")
    try:
        import pysam
        cand_inc.extend(Path(p) for p in pysam.get_include())
    except Exception:
        pass
    pkg_cfg = shutil.which("pkg-config")
    if pkg_cfg:
        cp = subprocess.run([pkg_cfg, "--cflags-only-I", "htslib"], capture_output=True, text=True)
        if cp.returncode == 0:
            for tok in cp.stdout.split():
                if tok.startswith("-I"):
                    cand_inc.append(Path(tok[2:]))
    cand_inc.extend([Path("/usr/include"), Path("/usr/local/include")])
    hts_inc = next((d for d in cand_inc if (d / "htslib" / "faidx.h").is_file()), None)
    if hts_inc is None:
        pytest.skip("htslib/faidx.h not available on this host")
    include += ["-isystem", str(hts_inc)]
    omp_flag = []
    omp_probe = tmp_path / "omp_probe.cpp"
    omp_probe.write_text("int main(){return 0;}\n")
    if subprocess.run([gxx, "-fopenmp", str(omp_probe), "-o", str(tmp_path / "omp_probe")], capture_output=True).returncode == 0:
        omp_flag = ["-fopenmp"]
    subprocess.run([gxx, "-std=c++20", "-O3", *omp_flag, *include, str(source), "-o", str(program)], check=True)
    subprocess.run([str(program)], check=True)
