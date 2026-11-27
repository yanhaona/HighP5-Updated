# LSTM training workload

## Model

This workload trains a single-layer LSTM sequence classifier:

1. Input: six time steps with four features at each step.
2. Hidden width: five LSTM cells, with zero initial hidden and cell states.
3. Gates are ordered input, forget, output, and candidate. The forget-gate bias starts at 0.5.
4. A dense three-class head uses stable softmax and cross-entropy.
5. Training uses full-batch mean gradients, backpropagation through time, and one SGD update per epoch.

All reference versions use the same inputs and update rule. MPI ranks and
pthreads divide independent sequences, accumulate local gradients, then sum
those gradients before each update. The hybrid combines MPI and pthreads.

## Files

- `compilers/segmented-backend/sample/code/LSTM-Training.it`: HighP5 draft for the segmented backend.
- `reference/lstm_sequential.cpp`: sequential C++ reference.
- `reference/lstm_pthreads.cpp`: POSIX pthread reference.
- `reference/lstm_mpi.cpp`: MPI sequence partition and gradient all-reduce.
- `reference/lstm_hybrid.cpp`: MPI plus pthread reference.
- `reference/lstm_common.hpp`: shared model math, binary I/O, backpropagation, and outputs.
- `tools/generate_inputs.py`: deterministic data and parameter generator.
- `sample-inputs/`: a small 16-sequence input bundle.
- `jobs/`: PJM templates for one-node sequential/pthread and 8/16/32-node MPI/hybrid jobs.
- `../highp5-language-feedback.md`: HighP5 feature notes, limitations, and suggestions.

Arrays use the repository convention: ASCII dimension headers followed by
contiguous little-endian data. Model and sequence values are doubles; labels
are signed 32-bit integers. The references output final parameters, loss history,
and final probabilities.

## Build and run references

From this directory:

```sh
g++ -O3 -std=c++11 -pthread reference/lstm_sequential.cpp -o lstm-sequential
g++ -O3 -std=c++11 -pthread reference/lstm_pthreads.cpp -o lstm-pthreads
mpic++ -O3 -std=c++11 -pthread reference/lstm_mpi.cpp -o lstm-mpi
mpic++ -O3 -std=c++11 -pthread reference/lstm_hybrid.cpp -o lstm-hybrid
python3 tools/generate_inputs.py --directory inputs
./lstm-sequential inputs 5 0.01 output-seq
./lstm-pthreads inputs 5 0.01 output-pthread 12
mpiexec -n 8 ./lstm-mpi inputs 5 0.01 output-mpi
mpiexec -n 8 ./lstm-hybrid inputs 5 0.01 output-hybrid 12
```

Fugaku wrapper examples (adjust options to the project's compiler environment):

```sh
FCCpx -O3 -std=c++14 -pthread reference/lstm_sequential.cpp -o lstm-sequential
FCCpx -O3 -std=c++14 -pthread reference/lstm_pthreads.cpp -o lstm-pthreads
mpiFCCpx -O3 -std=c++14 -pthread reference/lstm_mpi.cpp -o lstm-mpi
mpiFCCpx -O3 -std=c++14 -pthread reference/lstm_hybrid.cpp -o lstm-hybrid
```

Each reference logs input processing, computation, communication/synchronization,
and output processing seconds. The sequential communication/synchronization
time is zero. Pthread worker startup/join and gradient merging are categorized
as synchronization; MPI broadcast, all-reduce, and final barrier are included.
The segmented backend emits per-segment timing logs; its compute/communication
split is an estimate, as described in the feedback file.

Replace `YOUR_GROUP` in the PJM scripts with the Fugaku group assigned to your
account and confirm your project's resource limits. No LSTM code has been
compiled or run yet. The HighP5 draft particularly needs validation of gate
state partitioning, cross-partition recurrent reductions, and reverse-time loop
semantics before performance comparisons.
