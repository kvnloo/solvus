"""Changed bases told by one model: how often a molecule is misread, and as what."""
from __future__ import annotations

import pytest

from sequencer import sample
from test_v090 import calls, passed


@pytest.mark.parametrize("damaged", [(0.02, 0.0), (0.0, 0.02)])
def test_what_is_misread_is_the_base_that_the_person_has(tmp_path, damaged):
    """The same person twice; in one library cytosines are read as thymines, as after formalin. Where the reference has another
    base than both copies of the person, these are thymines at a place of an adenine, and as common as anywhere"""
    s = sample(61, size=400_000, depth=(100, 100), repeats=0, het=4e-3, damaged=damaged)
    assert not passed(calls(s, tmp_path))


def test_new_bases_are_found_among_damaged_ones(tmp_path):
    s = sample(62, size=400_000, depth=(100, 100), repeats=0, het=4e-3, snvs=100, share=0.3, damaged=(0.02, 0.0))
    found = passed(calls(s, tmp_path))
    assert found <= s.truth
    assert len(found) >= 0.9 * len(s.truth)
