# Feed-forward network training workload

This is a separate extension of the inference example. It leaves
`highp5/Feed-Forward-Network.it` and `reference/ffn_reference.cpp` unchanged.

## Model and objective

The model is a dense network with one ReLU hidden layer and a softmax output
layer. For sample `n`:

```text
z1 = x[n] * w1 + b1
a1 = ReLU(z1)
z2 = a1 * w2 + b2
p[c] = exp(z2[c] - max(z2)) / sum_j exp(z2[j] - max(z2))
loss = -log(p[label[n]])
```

The implementation evaluates the loss with the equivalent stable
log-sum-exp expression. It uses cross-entropy, backpropagation, and online
stochastic gradient descent (SGD). Each example updates the parameters before
the next example; the sample order is fixed. The reported epoch loss is the
mean cross-entropy measured before each sample's update.

For the output layer, `dZ2 = p - one_hot(label)`. The code propagates this
through `w2`, applies the ReLU derivative, and updates both weight matrices and
bias vectors with the same learning rate. Arithmetic and parameters are
double-precision.

## Inputs and outputs

Run `tools/generate_training_inputs.py` to produce deterministic `x.bin`,
`labels.bin`, `w1.bin`, `b1.bin`, `w2.bin`, and `b2.bin`. Real-valued arrays use
the repository binary format: dimensions on the first line, then contiguous
little-endian doubles. Labels use the same dimension header followed by
little-endian signed 32-bit integers.

The C++ reference writes final weights and biases, final probabilities, and
one mean loss per epoch. The HighP5 source binds the same outputs. Default
dimensions are batch=16, input=8, hidden=6, classes=3; defaults are intended
for correctness bring-up, not meaningful performance measurement.

## LPS design

The online-SGD sample loop is sequential because each update affects the next
sample. Within one sample, hidden neurons are independent and form `Space B`;
output classes are independent and form `Space C`. The softmax maximum and
normalization sum reduce from `Space C` to parent `Space A`. Hidden-gradient
calculation reads the old output weights before `Space C` updates them.

This first training design targets one shared-memory node so all model
parameters have a single update order. Mapping these spaces to a Fugaku PPS,
choosing the supported math-library/compiler path, and validating the source
with the HighP5 compiler remain later steps.

## Reference command

```text
g++ -O2 -std=c++11 reference/ffn_training_reference.cpp -o ffn_training_reference
tools/generate_training_inputs.py --directory inputs
mkdir -p outputs
./ffn_training_reference inputs 5 0.1 outputs
```

The HighP5 program is `highp5/Feed-Forward-Network-Training.it`. Its runtime
arguments are the six input file paths, epoch count, learning rate, and output
file paths; see its `Program` block for the exact argument names.

The C++ reference logs input processing, computation, zero
communication/synchronization time, and output processing. The segmented
backend writes per-segment HighP5 timing lines for input/setup, task execution,
communication, and LPS wait; see `workloads/highp5-language-feedback.md` for
how its compute/communication-sync split is estimated.
