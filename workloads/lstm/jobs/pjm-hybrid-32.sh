#!/bin/bash
# Four MPI ranks per node; hybrid jobs use 12 pthread workers per rank.
# Replace the account group before submission.
#PJM --gname YOUR_GROUP
#PJM -L "rscgrp=small1"
#PJM -L "node=32"
#PJM -L "elapse=10:00"
#PJM --mpi "max-proc-per-node=4"
#PJM -S
set -eu
cd "$PJM_O_WORKDIR"
mpiexec -n 128 ./lstm-hybrid inputs 5 0.01 output-hybrid-32 12
