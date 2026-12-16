#!/usr/bin/env python3
import argparse
import json
import sys


def parse_args():
    parser = argparse.ArgumentParser(description="Split up fastq files by barcode")
    parser.add_argument(
        "--processing",
        dest="processing_file",
        action="store",
        required=True,
        help="processing.json to use (mandatory)",
    )
    parser.add_argument(
        "--barcodes",
        dest="barcodes_file",
        action="store",
        required=True,
        help="barcode output to compare",
    )
    parser.add_argument(
        "--bcmask",
        dest="barcodes_mask",
        action="store",
        required=True,
        help="barcode mask to assess",
    )
    args = parser.parse_args()
    return args


# Generates the barcode reporting mask from processing.json
# Returns a list of all barcode lengths represented in the data
def get_barcode_masks(json_data):
    masks = []
    read_length = json_data["flowcell"]["read_length"]
    index_length = json_data["flowcell"]["index_length"]
    barcode_lengths = get_barcode_lengths(json_data)

    # determines the n's in the mask
    def format_difference(x):
        if index_length - int(x) <= 0:
            return ""
        else:
            return "n" + str(index_length - int(x))

    for length in barcode_lengths:
        parts = length.split("-")

        for i, x in enumerate(parts):
            if x == "0":
                parts[i] = "n" + str(index_length - int(x))
            else:
                parts[i] = "i{}{}".format(x, format_difference(x))

        mask = "y{0},{1},{2},y{0}".format(read_length, parts[0], parts[1])
        masks.append(mask)

    return masks


# Determines how many different sizes of barcodes there are and returns a set of them
def get_barcode_lengths(json_data):
    # in case barcode sequence is null
    max_len = json_data["flowcell"]["index_length"]

    def format_length(x):
        if x:
            return min(max_len, len(x["sequence"]))
        else:
            return 0

    # set of each unique length in the data
    lengths = set(
        [
            "{}-{}".format(
                format_length(lib["barcode1"]), format_length(lib["barcode2"])
            )
            for lib in json_data["libraries"]
        ]
    )

    # Nothing to count for libraries without barcodes
    lengths.discard("0-0")

    return sorted(lengths)


def main(argv):
    args = parse_args()
    barcodes = json.load(open(args.barcodes_file))
    process = json.load(open(args.processing_file))
    mask = args.barcodes_mask

    index_length = process["flowcell"]["index_length"]
    counts = {lane["LaneIndex"]: lane["Counts"] for lane in barcodes["Lanes"]}

    checked = 0
    missing = []
    for lib in process["libraries"]:
        # only look at libraries with the same mask
        if get_barcode_masks({**process, "libraries": [lib]}) != [mask]:
            continue
        checked += 1

        # check to see if the barcode is represented in the report
        bcs = [lib["barcode1"]["reverse_sequence"][:index_length]]
        if lib["barcode2"] is not None:
            bcs.append(lib["barcode2"]["sequence"][:index_length])
        if "".join(bcs) not in counts.get(lib["lane"], {}):
            missing.append((lib["lane"], lib["samplesheet_name"], "-".join(bcs)))

    if not checked:
        print("ERROR: no libraries match mask {}".format(mask))
        return 1

    print(
        "{}: mask {}, {} of {} libraries missing from the barcode report".format(
            "FAIL" if missing else "PASS", mask, len(missing), checked
        )
    )
    for lib_info in sorted(missing):
        print("  MISSING  lane {}  {}  {}".format(*lib_info))

    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
