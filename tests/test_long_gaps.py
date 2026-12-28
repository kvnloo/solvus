"""Gaps longer than a read can span: what the aligner cut off tells them."""
from __future__ import annotations

import numpy as np

from sequencer import Edit, Molecule, left_most, sample, vcf
from test_v090 import calls, passed


def test_long_gaps_are_told_by_what_was_cut_off(tmp_path):
    """Deletions and tandem duplications of 60 to 700 bases and insertions of 60 to 120, on one copy in half of the tumour's
    molecules. Reads of 150 bases that end beyond such a gap are cut off there"""
    ref = sample(41, size=260_000, depth=(0, 0), repeats=60).ref
    word = np.random.default_rng(7)
    planted = []
    for i, n in enumerate((60, 100, 150, 250, 400, 700)):
        planted += [Edit(10_000 + 12_000 * i, n, ""), Edit(90_000 + 12_000 * i, 0, ref[90_000 + 12_000 * i - n : 90_000 + 12_000 * i])]
    planted += [Edit(170_000 + 12_000 * i, 0, "".join("ACGT"[b] for b in word.integers(0, 4, n))) for i, n in enumerate((60, 80, 100, 120))]
    s = sample(41, size=260_000, depth=(60, 60), repeats=60, snvs=10, gaps=6, share=0.5, extra=planted)
    assert s.ref == ref
    found, long = passed(calls(s, tmp_path)), {vcf(ref, left_most(ref, e)) for e in planted}
    print("long gaps found", len(found & long), "of", len(long), "| small changes", len(found & s.truth - long), "of", len(s.truth - long), "| others", len(found - s.truth))
    assert sorted((at, len(b) - len(a)) for at, a, b in long - found) == []
    assert sorted((at, len(b) - len(a)) for at, a, b in found - s.truth) == []
    assert len(found & s.truth - long) >= 14
    # the other way round nothing is new
    for m in s.molecules:
        m.library = 1 - m.library
    assert not passed(calls(s, tmp_path / "turned"))


def test_adapters_are_no_insertions(tmp_path):
    """Molecules shorter than their reads: these go on into the adapter. Where several molecules begin and end, what is behind their
    ends looks like bases that came in between them"""
    s = sample(42, size=120_000, depth=(60, 60), repeats=30, snvs=6, gaps=4, share=0.5)
    adapter = "".join("ACGT"[b] for b in np.random.default_rng(8).integers(0, 4, 70))
    for at in range(10_000, 110_000, 10_000):
        for k in range(8):  # some end here and some begin, of the tumour
            start = at - 90 - k if k % 2 else at
            s.molecules.append(Molecule(0, start, [(0, at - start or 95), (0, at - start or 95)], [], [], at - start or 95, beyond=(adapter[:50], adapter[-50:])))
    s.molecules.sort(key=lambda m: m.start)
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 8


def test_an_inherited_copy_beside_its_original_is_not_new(tmp_path):
    """Stretches of 70 to 120 bases stand twice on one of the inherited copies, the only one that the tumour has left. Half of
    its reads there start in the second of the two and go on as if there were only one: that does not say that the molecule
    lacks the other. The normal has few reads, and at some places none that shows both"""
    ref = sample(43, size=300_000, depth=(0, 0), repeats=60).ref
    places = [(9_000 + 14_000 * i, 70 + 10 * (i % 6)) for i in range(20)]
    s = sample(43, size=300_000, depth=(60, 9), repeats=60, snvs=12, gaps=4, share=0.4, kept=(0.03, 1.0), old=[(Edit(at, 0, ref[at - n : at]), 0) for at, n in places])
    assert s.ref == ref
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 8


def test_few_of_very_many_molecules_are_mistaken(tmp_path):
    """A stretch that the reference has once and the genome hundreds of times: of 24,000 molecules of the tumour there twelve
    leave out the same 400 bases, of 12,000 of the normal none. So few of so many are mistakes of the library or the aligner"""
    s = sample(44, size=120_000, depth=(60, 40), repeats=30, snvs=6, gaps=4, share=0.5)
    rng, at = np.random.default_rng(9), 60_000
    for library, n, mistaken in ((0, 24_000, 12), (1, 12_000, 0)):
        for k in range(n):
            wrong = k < mistaken
            start = at - int(rng.integers(40, 110)) if wrong else at - 500 + int(rng.integers(0, 900))
            s.molecules.append(Molecule(library, start, [(0, 150), (200, 150)], [Edit(at, 400, "")] if wrong else [], [], 350))
    s.molecules.sort(key=lambda m: m.start)
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 8
