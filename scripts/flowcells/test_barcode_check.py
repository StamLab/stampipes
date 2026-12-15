#!/usr/bin/env python3
import json
import sys

import barcode_check
import pytest

MASK_8 = "y211,i8n9,i8n9,y211"
MASK_10 = "y211,i10n7,i10n7,y211"
MASK_SINGLE = "y211,i8n9,n17,y211"


def make_library(name, lane, bc1, bc2=None):
    """bc1 and bc2 are given as they appear in the barcode report"""
    return {
        "samplesheet_name": name,
        "lane": lane,
        # The check should never use the forward sequence of barcode1
        "barcode1": {"sequence": "N" * len(bc1), "reverse_sequence": bc1},
        "barcode2": {"sequence": bc2, "reverse_sequence": "N" * len(bc2)}
        if bc2
        else None,
    }


LIBRARIES = [
    make_library("LP1", 1, "AAAAAAAA", "CCCCCCCC"),
    make_library("LP2", 2, "GGGGGGGG", "TTTTTTTT"),
    make_library("LP3", 1, "ACACACACAC", "GTGTGTGTGT"),
    make_library("LP4", 2, "CTCTCTCT"),
]


@pytest.fixture
def run_check(tmp_path, monkeypatch, capsys):
    def run(mask, lanes, index_length=17):
        processing = tmp_path / "processing.json"
        processing.write_text(
            json.dumps(
                {
                    "flowcell": {"read_length": 211, "index_length": index_length},
                    "libraries": LIBRARIES,
                }
            )
        )
        report = tmp_path / "barcodes.json"
        report.write_text(
            json.dumps(
                {
                    "Lanes": [
                        {"LaneIndex": lane, "Counts": {bc: {"Total": 1} for bc in bcs}}
                        for lane, bcs in lanes.items()
                    ]
                }
            )
        )
        argv = ["barcode_check.py", "--processing", str(processing)]
        argv += ["--barcodes", str(report), "--bcmask", mask]
        monkeypatch.setattr(sys, "argv", argv)
        status = barcode_check.main(argv)
        return status, capsys.readouterr().out.splitlines()

    return run


@pytest.mark.parametrize(
    "mask,lanes,total",
    [
        (MASK_8, {1: ["AAAAAAAACCCCCCCC"], 2: ["GGGGGGGGTTTTTTTT"]}, 2),
        (MASK_10, {1: ["ACACACACACGTGTGTGTGT"], 2: []}, 1),
        (MASK_SINGLE, {1: [], 2: ["CTCTCTCT"]}, 1),
    ],
)
def test_each_length_passes(run_check, mask, lanes, total):
    status, output = run_check(mask, lanes)
    assert status == 0
    assert output == [
        f"PASS: mask {mask}, 0 of {total} libraries missing from the barcode report"
    ]


def test_barcode_in_wrong_lane_is_missing(run_check):
    both = ["AAAAAAAACCCCCCCC", "GGGGGGGGTTTTTTTT"]
    status, output = run_check(MASK_8, {1: both, 2: []})
    assert status == 1
    assert output == [
        f"FAIL: mask {MASK_8}, 1 of 2 libraries missing from the barcode report",
        "  MISSING  lane 2  LP2  GGGGGGGG-TTTTTTTT",
    ]


def test_lane_absent_from_report_is_missing(run_check):
    status, output = run_check(MASK_8, {1: ["AAAAAAAACCCCCCCC"]})
    assert status == 1
    assert len(output) == 2


def test_barcodes_truncated_to_index_read(run_check):
    lanes = {1: ["AAAAAAAACCCCCCCC", "ACACACACGTGTGTGT"], 2: ["GGGGGGGGTTTTTTTT"]}
    status, output = run_check("y211,i8,i8,y211", lanes, index_length=8)
    assert status == 0
    assert "0 of 3" in output[0]


def test_unknown_mask_is_an_error(run_check):
    status, output = run_check("y211,i6n11,i6n11,y211", {1: [], 2: []})
    assert status == 1
    assert output[0].startswith("ERROR")
