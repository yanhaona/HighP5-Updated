#!/usr/bin/env python3
"""Generate deterministic sequence data and initial parameters for an LSTM."""

import argparse
import math
import struct
from pathlib import Path


def write_array(path, dimensions, values, scalar_format="d"):
    count = math.prod(dimensions)
    if count != len(values):
        raise ValueError("{}: expected {} values, got {}".format(path, count, len(values)))
    header = "*".join(str(dimension) for dimension in dimensions).encode("ascii") + b"\n"
    path.write_bytes(header + struct.pack("<{}{}".format(count, scalar_format), *values))


def pattern(count, multiplier, offset, scale):
    return [(((i * multiplier + offset) % 97) - 48) / scale for i in range(count)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, default=32768)
    parser.add_argument("--directory", type=Path, default=Path("inputs"))
    args = parser.parse_args()
    if args.batch <= 0:
        parser.error("--batch must be positive")
    args.directory.mkdir(parents=True, exist_ok=True)

    sequence_values = [((i * 23 + 5) % 103 - 51) / 100.0 for i in range(args.batch * 6 * 4)]
    write_array(args.directory / "sequences.bin", (args.batch, 6, 4), sequence_values)
    write_array(args.directory / "labels.bin", (args.batch,), [i % 3 for i in range(args.batch)], "i")
    write_array(args.directory / "input_weights.bin", (4, 20), pattern(80, 17, 3, 300.0))
    write_array(args.directory / "recurrent_weights.bin", (5, 20), pattern(100, 19, 7, 350.0))
    gate_bias = pattern(20, 7, 11, 500.0)
    for h in range(5):
        gate_bias[5 + h] += 0.5  # forget gate bias
    write_array(args.directory / "gate_bias.bin", (20,), gate_bias)
    write_array(args.directory / "output_weights.bin", (5, 3), pattern(15, 29, 13, 300.0))
    write_array(args.directory / "output_bias.bin", (3,), pattern(3, 13, 23, 300.0))
    print("Wrote LSTM inputs: batch={}, steps=6, input=4, hidden=5, classes=3 to {}".format(
        args.batch, args.directory))


if __name__ == "__main__":
    main()
