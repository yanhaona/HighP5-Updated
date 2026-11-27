# CNN training workload

## Model

This workload is a single-channel CNN classifier trained with batch SGD:

1. Input: 8×8 grayscale image.
2. Two 3×3 valid convolution filters, stride 1, each with a bias.
3. ReLU activation.
4. Non-overlapping 2×2 max pooling with stride 2.
5. Flatten the resulting 2×3×3 tensor (18 values) into a dense layer with 3
   output classes.
6. Stable softmax, cross-entropy, and backpropagation through the dense layer,
   pooling switches, ReLU, and convolution filters.

All reference versions use the same fixed sample order, initial parameters,
full-batch mean gradient, and one parameter update per epoch. The sample batch
is distributed across workers; gradients and loss are summed before the update.
This gives sequential, pthread, MPI, and MPI+pthreads the same mathematical
training rule, up to floating-point reduction order.

## Files

- `compilers/segmented-backend/sample/code/CNN-Training.it`: HighP5 task and
  LPS expression in the segmented-backend sample directory.
- `reference/cnn_sequential.cpp`: sequential C++ implementation.
- `reference/cnn_pthreads.cpp`: shared-memory implementation using the POSIX
  `pthread_create` and `pthread_join` API.
- `reference/cnn_mpi.cpp`: MPI implementation, with rank 0 reading the files
  and broadcasting the input/model before per-epoch gradient all-reduce.
- `reference/cnn_hybrid.cpp`: MPI plus pthread implementation.
- `reference/cnn_common.hpp`: common tensor dimensions, binary I/O, CNN
  forward/backpropagation, gradient operations, and output writer.
- `tools/generate_inputs.py`: deterministic sample images, labels, and initial
  parameters.
- `sample-inputs/`: a small 16-image dataset for quick bring-up.
- `jobs/`: Fugaku PJM job templates for one-node serial/pthread runs and
  8/16/32-node MPI/hybrid runs.
- `../highp5-language-feedback.md`: current HighP5 feature notes, limitations,
  and proposed language improvements.

Generated arrays use the repository binary convention: an ASCII dimension
header followed by contiguous little-endian values. Image and model values are
64-bit doubles; labels are signed 32-bit integers.

## Build and run references

Portable/local build commands from this directory:

```sh
g++ -O3 -std=c++11 -pthread reference/cnn_sequential.cpp -o cnn-sequential
g++ -O3 -std=c++11 -pthread reference/cnn_pthreads.cpp -o cnn-pthreads
mpic++ -O3 -std=c++11 -pthread reference/cnn_mpi.cpp -o cnn-mpi
mpic++ -O3 -std=c++11 -pthread reference/cnn_hybrid.cpp -o cnn-hybrid
python3 tools/generate_inputs.py --directory inputs
mkdir -p output-seq output-pthread output-mpi output-hybrid
./cnn-sequential inputs 5 0.01 output-seq
./cnn-pthreads inputs 5 0.01 output-pthread 12
mpiexec -n 8 ./cnn-mpi inputs 5 0.01 output-mpi
mpiexec -n 8 ./cnn-hybrid inputs 5 0.01 output-hybrid 12
```

For Fugaku cross-compilation from a login node, use its Fujitsu wrappers (the
site compiler release may require options from your project environment):

```sh
FCCpx -O3 -std=c++14 -pthread reference/cnn_sequential.cpp -o cnn-sequential
FCCpx -O3 -std=c++14 -pthread reference/cnn_pthreads.cpp -o cnn-pthreads
mpiFCCpx -O3 -std=c++14 -pthread reference/cnn_mpi.cpp -o cnn-mpi
mpiFCCpx -O3 -std=c++14 -pthread reference/cnn_hybrid.cpp -o cnn-hybrid
```

Each program logs input processing, computation, communication/synchronization,
and output processing seconds. Sequential communication/synchronization time
is zero. Pthread synchronization time includes worker startup/join and local
gradient merging. MPI synchronization time includes input broadcast and
gradient/loss all-reduces.

The segmented-backend generated program writes timing lines to its per-segment
log file. Input processing is reported with task setup. It also logs measured
communication, LPS barrier wait accumulated across threads, and an estimated
computation/communication-synchronization split. Treat that split as an
estimate because thread wait time is averaged across the segment and can
overlap other work.

The job files contain a placeholder PJM group name. Update it to the group
assigned to your Fugaku account before submission. Confirm resource-group and
runtime limits for the project before submitting large-node jobs.

HighP5 compilation and all reference execution/comparison are pending; no
compiler or runtime validation has been done as part of code generation.

The HighP5 decomposition currently parallelizes the convolution filter axis
in `Space B`; the example has two filters, so this is a language-feature
demonstration rather than a high-throughput mapping. Its sample loop is
sequential while it accumulates the full-batch gradients. The reference codes
parallelize independent samples and combine the gradients each epoch.
