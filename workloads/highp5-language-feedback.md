# HighP5 language feedback from the CNN implementation

This is a running engineering note for the AI workloads. It records what the
segmented-backend examples demonstrate, where CNN required lower-level
expression, and proposed language additions. The CNN `.it` source has not been
compiled, so items marked **needs compiler validation** are implementation
risks inferred from the available segmented-backend samples, not confirmed
compiler errors.

## Existing features used

- `Program`, `Task`, `TaskEnvironment`, `bind_input`, and `bind_output` express
  workload data and execution.
- `Define`, `Environment`, `Initialize`, and `Stages` separate array shape,
  storage, initialization, and operations.
- `Space A` and partitioned `Space B` model sequential training control and
  filter-parallel convolution work.
- `do` loops, conditionals, array dimensions, reductions, and stage calls
  express convolution, ReLU, pooling, softmax, and gradient accumulation.
- `@Extern` provides `exp` and `log` through C++ `math.h` for stable
  softmax and cross-entropy.
- The segmented backend generates per-segment timing logs around task setup,
  execution, and communication. The code-generation log labels were made
  explicit for input/setup, task execution, measured communication, and total
  program elapsed time.

## Limitations encountered and suggestions

| Limitation or friction | Effect in this CNN | Suggested language enhancement |
|---|---|---|
| No demonstrated max-with-index reduction | Max pooling has to compare its four values explicitly and save a switch index for backpropagation. | Add a `max_with_index` reduction that returns both the maximum and its source index, with deterministic tie handling. |
| No demonstrated tensor convolution/window operator | Convolution is written as nested index loops and a reduction over the kernel. | Add a window/stride/padding iterator over tensor dimensions, while preserving the LPS partition mapping. |
| No demonstrated scatter/atomic update or indexed gradient accumulation | Pooling backprop is simplest only because non-overlapping 2×2 windows have disjoint destinations. Overlapping windows would need a conflict-safe accumulation pattern. | Add atomics or a compiler-recognized gather/reduction form for indexed updates, and document when a reduction is deterministic. |
| Cross-LPS reductions are shown mainly for scalar results | Filter gradients reduce over spatial positions, while softmax and dense gradients have other reduction axes; mapping these partial values between LPS levels is not obvious from current examples. | Support array-valued reductions and explicit reduction destinations such as `Space A: gradient[f][ky][kx]`; provide examples with multidimensional tensors. |
| Tensor shape constraints are manually derived | Output and pooling shapes are calculated from input and kernel dimensions in initialization. | Add shape expressions or built-in convolution/pooling shape functions, including validation of stride, padding, and divisibility. |
| The current segmented samples do not demonstrate neural-network training synchronization or optimized collectives | This example uses batch-gradient accumulation and a single shared-memory target model; distributed updates need compiler-backed reduction and synchronization semantics. | Document barriers and replicated/mutated data rules, then add a multi-LPS training example with an explicit gradient all-reduce. |
| Parallelizing the sample axis while keeping batch-SGD semantics needs an array-valued reduction for each parameter gradient | The current HighP5 draft leaves the sample loop sequential and only partitions convolution filters; with two filters, this exposes little parallel work. | Add deterministic array reductions across an LPS, then express each sample's gradients as partial contributions followed by a parameter-wise batch reduction. |
| C++ math integration is available through `@Extern`, but math behavior is not described by the examples | Stable softmax relies on external `exp` and `log` calls. | Provide standard math intrinsics with declared precision and target-library mapping, or a reusable math module. |
| Communication durations and LPS barrier wait durations use different aggregation methods | The backend reports measured communication time and accumulated LPS wait thread-seconds; converting the latter to a phase wall-time estimate by averaging threads can miss overlap and imbalance. | Track per-thread barrier totals and report the maximum, with a clearly defined treatment of overlap; use monotonic clocks consistently. |

## Validation still required

Rebuild the segmented-backend compiler after the timing instrumentation changes, then
compile `compilers/segmented-backend/sample/code/CNN-Training.it` and the FFN
`.it` programs. Confirm the emitted timing lines in each segment log. Also
correct parser/type/partition issues revealed by that compile; in particular,
confirm array-valued dimension assignments, scalar reduction initialization
across repeated samples, stage execution in `Space B`, and partition annotation
syntax. Then compare probabilities, losses, and updated parameters against the
sequential references.

# HighP5 language feedback from the RNN implementation

The RNN draft targets only `compilers/segmented-backend`. It demonstrates the
existing stage, loop, scalar reduction, array, `@Extern`, and LPS partition
features for an Elman recurrent classifier with softmax, cross-entropy, and
backpropagation through time. As with the CNN draft, it has not been compiled;
items below are observed limitations in the available examples or risks that
still need compiler validation.

| Limitation or friction | Effect in this RNN | Suggested language enhancement |
|---|---|---|
| Recurrent time steps have a strict dependency on the preceding hidden state | The time axis must execute sequentially; parallelizing time directly changes the recurrence or requires a specialized algorithm. | Add a documented scan/recurrence construct that expresses dependencies and lets the backend choose a legal schedule. |
| BPTT traverses the sequence in reverse and carries a hidden-state gradient backward | The reverse-time loop and derivative state are manually expressed. | Add reverse iterators and a recurrence-gradient abstraction with explicit forward caches. |
| Sample-parallel full-batch training needs an array-valued reduction for every parameter gradient | The HighP5 draft accumulates samples sequentially to preserve the batch-SGD update; C++ references split samples and reduce their gradients. | Add deterministic tensor reductions across LPS partitions, including explicit gradient reduction destinations. |
| Recurrent matrix products combine a partitioned hidden dimension with reductions over hidden units | The available examples do not establish all cross-partition reduction and replicated-state semantics needed for a scalable hidden-axis partition. | Document and support reduction of partitioned tensor values across LPS levels, with data ownership and synchronization rules. |
| Per-sample hidden-state caches are reused while samples are processed serially | There is no demonstrated convenient batched tensor or sequence abstraction in the examples. | Add sequence and batch tensor types with shape-aware operations and a backend-neutral layout contract. |
| `tanh`, `exp`, and `log` use C++ `@Extern` calls | Math behavior, portability, and precision are tied to the selected target math library. | Provide standard math intrinsics/modules with specified precision and target mappings. |

Rebuild and compile the segmented backend before treating the RNN `.it` file as
validated. In particular, verify reverse-loop syntax, initialization/reset of
reduction variables per sample, array indexing with runtime dimensions, stage
calls inside `Space B`, and the interaction between partitioned hidden states
and recurrent reductions. Then compare losses, final probabilities, and all
updated parameters against the sequential C++ reference. Backend phase timing
splits also remain estimates as documented in the CNN section.

# HighP5 language feedback from the LSTM implementation

The LSTM draft targets only the segmented backend. It uses arrays, stage
expressions, scalar reductions, loops, `@Extern` math calls, and an LPS partition
to express four gates, hidden/cell state, softmax, and backpropagation through
time. The source has not been compiled; risks below need validation against the
actual parser, type checker, and runtime.

| Limitation or friction | Effect in this LSTM | Suggested language enhancement |
|---|---|---|
| Four gate affine transforms share input/recurrent matrices and gate-specific slices | The draft spells out the four reductions and gate index arithmetic manually. | Add a batched affine/gate operation with explicit gate axis and a documented memory layout. |
| Each timestep depends on both prior hidden state and prior cell state | Sequence time is inherently ordered for this model, limiting time-axis parallelism. | Add a scan/recurrence abstraction with multiple carried states and legal backend scheduling. |
| BPTT must carry hidden and cell derivatives in reverse time | The draft manually maintains two reverse dependencies and gate derivative formulas. | Add reverse scan support with forward-cache access and automatic or reusable recurrence-gradient patterns. |
| Sample-parallel full-batch SGD needs reductions over all 218 parameter-gradient values | The HighP5 version accumulates samples sequentially; the C++ variants parallelize samples and reduce gradients. | Add deterministic array-valued LPS reductions for parameter tensors and describe their synchronization cost. |
| Hidden-state partitioning interacts with recurrent affine reductions over hidden units | Existing examples do not clearly demonstrate the ownership and cross-LPS reduction needed for scalable recurrent layers. | Specify replicated versus distributed tensor semantics and provide collective reduction examples for recurrent workloads. |
| Gate dimension (four times hidden width) and state dimension (hidden width) are related shapes | Gate slice offsets and array shapes are derived manually. | Add shape expressions, tensor views/slices, and compile-time shape checking. |
| Sigmoid/tanh/softmax math relies on external C++ math functions | Precision and portability depend on the target library; the current sigmoid expression can overflow for large negative inputs. | Provide stable standard math intrinsics and target-specific implementations with defined precision. |

Before performance comparison, compile the HighP5 LSTM and validate its gate
array indexing, reduction reset behavior, reverse-time loop, and partitioned
state semantics. Compare the resulting losses, probabilities, and parameter
updates with the sequential reference. Backend phase split timing remains an
estimate because accumulated barrier waits can overlap computation.
