#!/usr/bin/env python3
"""Generate deterministic inputs and initial parameters for the CNN workload."""

import argparse
import math
import struct
from pathlib import Path


def write_array(path, dimensions, values, scalar_format="d"):
    expected = math.prod(dimensions)
    if len(values) != expected:
        raise ValueError("{}: expected {} values, got {}".format(path, expected, len(values)))
    header = "*".join(str(dimension) for dimension in dimensions).encode("ascii") + b"\n"
    path.write_bytes(header + struct.pack("<{}{}".format(expected, scalar_format), *values))


def pattern(count, multiplier, offset, scale):
    return [(((index * multiplier + offset) % 97) - 48) / scale for index in range(count)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, default=65536)
    parser.add_argument("--directory", type=Path, default=Path("inputs"))
    args = parser.parse_args()
    if args.batch <= 0:
        parser.error("--batch must be positive")
    args.directory.mkdir(parents=True, exist_ok=True)

    write_array(args.directory / "images.bin", (args.batch, 8, 8),
                [((index * 19 + 7) % 101) / 100.0 for index in range(args.batch * 64)])
    write_array(args.directory / "labels.bin", (args.batch,),
                [index % 3 for index in range(args.batch)], "i")
    write_array(args.directory / "conv_weights.bin", (2, 3, 3), pattern(18, 17, 3, 250.0))
    write_array(args.directory / "conv_bias.bin", (2,), pattern(2, 7, 5, 200.0))
    write_array(args.directory / "dense_weights.bin", (18, 3), pattern(54, 29, 11, 300.0))
    write_array(args.directory / "dense_bias.bin", (3,), pattern(3, 13, 23, 250.0))
    print("Wrote CNN training input: batch={}, image=8x8, filters=2, classes=3 to {}".format(
        args.batch, args.directory))


if __name__ == "__main__":
    main()
