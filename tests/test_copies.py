"""What the inherited copies of a chromosome tell about changed bases: reads that hold several inherited sites show which copy
they are from"""
from __future__ import annotations

import pytest

pytest.importorskip("pysam")

from sequencer import Edit, sample, vcf, write
from test_v090 import calls, passed


def only_the_other_copy(s, sites, misread: int, quality: int = 4) -> None:
    """at these inherited sites every molecule of the normal is from the copy without the change, but for so many that are from
    the other one and were read as the reference there, with a low quality"""
    for e, of in sites:
        left = misread
        for m in s.molecules:
            if m.library == 0 or not m.start + 50 < e.at < m.start + m.size - 50:
                continue
            carries = e in m.edits
            if carries and left:
                left -= 1
                at = e.at - m.start + sum(len(x.into) - x.out for x in m.edits if x.at < e.at)
                m.errors = [x for x in m.errors if x[0] != at] + [(at, ("ACGT".index(s.ref[e.at]) - "ACGT".index(e.into)) % 4)]
                m.doubts.append((at, quality))
            elif carries:
                end = m.start + m.size - sum(len(x.into) - x.out for x in m.edits)
                m.edits = [x for x in s.copies[1 - of] if m.start < x.at and x.at + x.out < end]
                m.size = end - m.start + sum(len(x.into) - x.out for x in m.edits)
                m.parts = [(0, m.size)]
                m.errors = [x for x in m.errors if x[0] < m.size]
                m.doubts = [x for x in m.doubts if x[0] < m.size]


@pytest.mark.parametrize("misread", [0, 1])
def test_an_inherited_base_that_a_thin_normal_does_not_show_is_not_new(tmp_path, misread):
    """The normal has nine molecules at a place, and at twelve inherited sites they are all from the copy that lacks the change
    (or one is not, but was misread there). Which copy the molecules are from tells these from new bases"""
    s = sample(51, size=900_000, depth=(60, 9), repeats=0, snvs=40, het=1.2e-3, long=25_000, error=2e-3)
    single = [(e, k) for k in (0, 1) for e in s.copies[k] if not e.gap and e not in s.copies[1 - k]]
    sites, last = [], 0
    for e, k in sorted(single, key=lambda x: x[0].at):
        if e.at - last > 65_000 and e.at < 860_000:
            sites.append((e, k))
            last = e.at
    assert len(sites) >= 12
    only_the_other_copy(s, sites, misread)
    found = passed(calls(s, tmp_path))
    hidden = {vcf(s.ref, e) for e, _ in sites}
    print(len(sites), 'hidden, called', len(found & hidden), '| new, called', len(found & s.truth), 'of', len(s.truth), '| others', len(found - s.truth - hidden))
    assert len(found & hidden) <= 2, sorted(found & hidden)
    assert len(found & s.truth) >= 32, sorted(s.truth - found)  # some new ones have no molecule of their copy in the normal
    assert len(found - s.truth - hidden) <= 2, sorted(found - s.truth - hidden)
