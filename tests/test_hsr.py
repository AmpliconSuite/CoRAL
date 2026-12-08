# ruff: noqa: INP001
from __future__ import annotations

import re
from typing import TYPE_CHECKING

import pysam
import pytest

from coral import hsr
from coral.datatypes import BPAlignments, Breakpoint, Node, Strand
from coral.global_state import STATE_PROVIDER

if TYPE_CHECKING:
    from pathlib import Path


@pytest.mark.parametrize(
    ("read_groups", "expected_support"),
    [
        pytest.param(("aa",), [], id="one-read-below-minimum"),
        pytest.param(("aab",), ["2"], id="two-distinct-reads"),
        pytest.param(("aaaaaaaaaab",), ["2"], id="below-maximum-by-read-name"),
        pytest.param(("ab", "ac"), ["3"], id="shared-read-across-clusters"),
    ],
)
def test_hsr_counts_distinct_supporting_reads(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    read_groups: tuple[str, ...],
    expected_support: list[str],
) -> None:
    bam = tmp_path / "empty.bam"
    chr_sizes = {"chr1": 100_000, "chr2": 100_000}
    header = {
        "SQ": [{"SN": name, "LN": size} for name, size in chr_sizes.items()]
    }
    with pysam.AlignmentFile(str(bam), "wb", header=header):
        pass
    cycles = tmp_path / "cycles.bed"
    cycles.write_text("chr2\t1000\t3000\n")
    cn = tmp_path / "cn.bed"
    cn.write_text("chr1\t0\t100000\t2\n")

    candidates = []
    for group_index, reads in enumerate(read_groups):
        first = Node("chr2", 2000 + 10 * group_index, Strand.FORWARD)
        second = Node("chr1", 3000, Strand.REVERSE)
        for pair_index, read in enumerate(reads, start=10 * group_index):
            pair = BPAlignments(read, pair_index, pair_index + 1)
            candidates.append(
                Breakpoint(
                    first,
                    second,
                    pair,
                    0,
                    was_reversed=True,
                    mapq1=60,
                    mapq2=60,
                )
            )

    # Supply synthetic breakpoints to the real clustering and refinement code.
    cluster = hsr.cluster_bp_list
    monkeypatch.setattr(hsr, "fetch", lambda _bam: ({}, {}))
    monkeypatch.setattr(
        hsr, "cluster_bp_list", lambda _bps, *args: cluster(candidates, *args)
    )
    monkeypatch.setattr(STATE_PROVIDER, "chr_sizes", chr_sizes)
    monkeypatch.setattr(hsr.plt, "xticks", lambda *_args: None)
    monkeypatch.setattr(hsr.plt, "savefig", lambda *_args: None)

    try:
        with cycles.open() as cycle_file, cn.open() as cn_file:
            hsr.locate_hsrs(
                bam, cycle_file, cn_file, str(tmp_path / "out"), 4, 100, 5
            )
    finally:
        hsr.plt.close()

    assert (
        re.findall(
            r"^Breakpoint .* Support =\s+(\d+)$",
            capsys.readouterr().out,
            re.MULTILINE,
        )
        == expected_support
    )
