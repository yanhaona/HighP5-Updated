#!/usr/bin/env python3
"""Generate deterministic inputs and initial parameters for FFN training."""

from __future__ import annotations

import argparse
import math
import struct
from pathlib import Path


def write_array(path: Path, dims: tuple[int, ...], values: list[float] | list[int], code: str) -> None:
    count = math.prod(dims)
    if len(values) != count:
        raise ValueError(f"{path}: expected {count} values, got {len(values)}")
    header = "*".join(str(dim) for dim in dims).encode("ascii") + b"\n"
    payload = struct.pack(f"<{count}{code}", *values)
    path.write_bytes(header + payload)


def patterned_values(count: int, multiplier: int, offset: int, scale: float) -> list[float]:
    return [(((i * multiplier + offset) % 101) - 50) / scale for i in range(count)]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, default=16)
    parser.add_argument("--input", type=int, default=8)
    parser.add_argument("--hidden", type=int, default=6)
    parser.add_argument("--classes", type=int, default=3)
    parser.add_argument("--directory", type=Path, default=Path("training-inputs"))
    args = parser.parse_args()

    dims = (args.batch, args.input, args.hidden, args.classes)
    if any(value <= 0 for value in dims):
        parser.error("all dimensions must be positive")

    args.directory.mkdir(parents=True, exist_ok=True)
    write_array(
        args.directory / "x.bin", (args.batch, args.input),
        patterned_values(args.batch * args.input, 17, 3, 100.0), "d",
    )
    write_array(
        args.directory / "labels.bin", (args.batch,),
        [n % args.classes for n in range(args.batch)], "i",
    )
    write_array(
        args.directory / "w1.bin", (args.input, args.hidden),
        patterned_values(args.input * args.hidden, 29, 11, 400.0), "d",
    )
    write_array(
        args.directory / "b1.bin", (args.hidden,),
        patterned_values(args.hidden, 7, 5, 300.0), "d",
    )
    write_array(
        args.directory / "w2.bin", (args.hidden, args.classes),
        patterned_values(args.hidden * args.classes, 37, 19, 400.0), "d",
    )
    write_array(
        args.directory / "b2.bin", (args.classes,),
        patterned_values(args.classes, 13, 23, 300.0), "d",
    )
    print(
        f"Wrote training inputs: batch={args.batch}, input={args.input}, "
        f"hidden={args.hidden}, classes={args.classes} to {args.directory}"
    )


if __name__ == "__main__":
    main()
