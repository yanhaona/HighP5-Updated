# Feed-forward network: first workload

## Step 1 — Problem definition

Implement one feed-forward inference pass with one hidden layer. For a batch of
examples, compute

```text
hidden[n,h] = ReLU(sum_d x[n,d] * w1[d,h] + b1[h])
scores[n,c] =       sum_h hidden[n,h] * w2[h,c] + b2[c]
```

The initial implementation uses double precision, row-major dense matrices,
and emits output scores (logits). It does not include softmax, loss calculation,
backpropagation, or weight updates. Those can be added as separate workloads or
later stages after this inference case is established.

Default input dimensions are batch=16, input=8, hidden=6, output=3. The input
generator accepts other positive dimensions. Generated inputs are deterministic
so the reference and HighP5 implementations receive identical data.

Each binary array uses the repository format: a dimension header such as
`16*8\n`, followed by contiguous little-endian doubles in row-major order. The
input files are `x.bin`, `w1.bin`, `b1.bin`, `w2.bin`, and `b2.bin`.

## Step 2 — Reference implementation

`reference/ffn_reference.cpp` is a straightforward C++ implementation of the
equations above. It reads the shared binary inputs and writes `scores.bin` in
the same format, so its output can be compared with the HighP5 output.

`tools/generate_inputs.py` creates deterministic inputs in that file format.

The sequential reference logs input processing, computation, zero
communication/synchronization time, and output processing. The segmented
backend emits per-segment HighP5 timing logs for input/setup, task execution,
communication, and LPS wait. Its computation/communication-sync split is an
estimate; see `workloads/highp5-language-feedback.md` for details.

## Step 3 — LPS design

Use one LPS, `Space A`, for independent examples in the batch:

- Partition the example axis of `x`, `hidden`, and `scores` into blocks.
- Replicate `w1`, `b1`, `w2`, and `b2` across those blocks.
- Compute each example's hidden activations and scores locally. Reductions over
  input features and hidden units remain within the example's assigned block.

This is a data-parallel inference design: examples do not depend on one another.
It avoids cross-partition reductions for this initial case. The physical PPS
mapping is intentionally left for the later hardware-mapping step.

## Step 4 — HighP5 implementation

`highp5/Feed-Forward-Network.it` expresses the two dense layers and the batch
partition in HighP5. Compile/run mappings and Fugaku-specific placement are not
included in this first four-step slice.
