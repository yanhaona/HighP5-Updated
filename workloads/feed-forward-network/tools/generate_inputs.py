#!/usr/bin/env python3
"""Create deterministic binary inputs for the feed-forward network example."""

from __future__ import annotations

import argparse
import math
import struct
from pathlib import Path


def write_array(path: Path, dims: tuple[int, ...], values: list[float]) -> None:
    expected = math.prod(dims)
    if len(values) != expected:
        raise ValueError(f"{path}: expected {expected} values, got {len(values)}")
    header = "*".join(str(dim) for dim in dims).encode("ascii") + b"\n"
    payload = struct.pack(f"<{expected}d", *values)
    path.write_bytes(header + payload)


def patterned_values(count: int, multiplier: int, offset: int, scale: float) -> list[float]:
    return [(((i * multiplier + offset) % 101) - 50) / scale for i in range(count)]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, default=16)
    parser.add_argument("--input", type=int, default=8)
    parser.add_argument("--hidden", type=int, default=6)
    parser.add_argument("--output", type=int, default=3)
    parser.add_argument("--directory", type=Path, default=Path("inputs"))
    args = parser.parse_args()

    dimensions = (args.batch, args.input, args.hidden, args.output)
    if any(value <= 0 for value in dimensions):
        parser.error("all dimensions must be positive")

    args.directory.mkdir(parents=True, exist_ok=True)
    write_array(
        args.directory / "x.bin",
        (args.batch, args.input),
        patterned_values(args.batch * args.input, 17, 3, 100.0),
    )
    write_array(
        args.directory / "w1.bin",
        (args.input, args.hidden),
        patterned_values(args.input * args.hidden, 29, 11, 125.0),
    )
    write_array(
        args.directory / "b1.bin",
        (args.hidden,),
        patterned_values(args.hidden, 7, 5, 80.0),
    )
    write_array(
        args.directory / "w2.bin",
        (args.hidden, args.output),
        patterned_values(args.hidden * args.output, 37, 19, 150.0),
    )
    write_array(
        args.directory / "b2.bin",
        (args.output,),
        patterned_values(args.output, 13, 23, 90.0),
    )
    print(
        f"Wrote deterministic inputs: batch={args.batch}, input={args.input}, "
        f"hidden={args.hidden}, output={args.output} to {args.directory}"
    )


if __name__ == "__main__":
    main()
