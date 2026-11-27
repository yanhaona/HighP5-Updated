# RNN training workload

## Model

The workload trains a small Elman recurrent classifier on fixed length sequences:

1. Input sequence: 6 time steps with 4 features per step.
2. One tanh recurrent hidden layer with 5 units and an all-zero initial state.
3. A dense 3-class output, stable softmax, and cross-entropy loss.
4. Backpropagation through time, full-batch mean gradients, and one SGD update per epoch.

All four C++ variants use the same input, sample order, initial parameters and
update rule. MPI ranks and pthread workers divide the sample axis and sum
parameter gradients; hybrid combines both forms of parallelism.

## Files

- `compilers/segmented-backend/sample/code/RNN-Training.it`: HighP5 training draft for the segmented backend.
- `reference/rnn_sequential.cpp`: sequential C++ reference.
- `reference/rnn_pthreads.cpp`: POSIX pthread reference.
- `reference/rnn_mpi.cpp`: MPI sample partitioning and gradient all-reduce.
- `reference/rnn_hybrid.cpp`: MPI plus pthread reference.
- `reference/rnn_common.hpp`: shared model, input/output, forward/backward, and gradient routines.
- `tools/generate_inputs.py`: deterministic binary input generator.
- `sample-inputs/`: small 16-sequence example dataset.
- `jobs/`: PJM templates for sequential/pthread one-node runs and 8/16/32-node MPI/hybrid runs.
- `../highp5-language-feedback.md`: feature notes, limitations, and suggestions.

Binary arrays use an ASCII `*`-separated dimension header and contiguous
little-endian values. Model and sequence values are doubles; labels are signed
32-bit integers. The reference programs write the final five parameter arrays,
epoch loss history, and final probabilities to the output directory.

## Build and run references

From this directory:

```sh
g++ -O3 -std=c++11 -pthread reference/rnn_sequential.cpp -o rnn-sequential
g++ -O3 -std=c++11 -pthread reference/rnn_pthreads.cpp -o rnn-pthreads
mpic++ -O3 -std=c++11 -pthread reference/rnn_mpi.cpp -o rnn-mpi
mpic++ -O3 -std=c++11 -pthread reference/rnn_hybrid.cpp -o rnn-hybrid
python3 tools/generate_inputs.py --directory inputs
./rnn-sequential inputs 5 0.01 output-seq
./rnn-pthreads inputs 5 0.01 output-pthread 12
mpiexec -n 8 ./rnn-mpi inputs 5 0.01 output-mpi
mpiexec -n 8 ./rnn-hybrid inputs 5 0.01 output-hybrid 12
```

Fugaku wrapper examples (adapt compiler options to the loaded project environment):

```sh
FCCpx -O3 -std=c++14 -pthread reference/rnn_sequential.cpp -o rnn-sequential
FCCpx -O3 -std=c++14 -pthread reference/rnn_pthreads.cpp -o rnn-pthreads
mpiFCCpx -O3 -std=c++14 -pthread reference/rnn_mpi.cpp -o rnn-mpi
mpiFCCpx -O3 -std=c++14 -pthread reference/rnn_hybrid.cpp -o rnn-hybrid
```

Every reference reports `input_processing_seconds`, `computation_seconds`,
`communication_sync_seconds`, and `output_processing_seconds`. Sequential
communication/synchronization is zero. For pthreads, worker startup/join and
gradient merging are classified as synchronization; for MPI, broadcasts,
all-reduces, and the final barrier are included. These categories are useful
for comparison but phase boundaries and aggregation differ slightly by model.
The segmented-backend compiler emits per-segment timing logs; its estimated
computation/communication split should be interpreted with the caveat recorded
in the language feedback file.

PJM scripts contain `YOUR_GROUP`; replace it with the Fugaku group assigned to
your account and confirm project resource limits before submission. RNN HighP5
compilation and all reference execution/comparison remain pending. The HighP5
draft uses sample-sequential full-batch gradient accumulation; segmented-backend
array reductions across samples are not demonstrated by the available examples.
