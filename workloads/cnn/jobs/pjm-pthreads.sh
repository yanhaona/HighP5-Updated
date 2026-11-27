#!/bin/bash
# One Fugaku node: 12 threads per process is one 12-core CMG.
# Replace the account group before submission.
#PJM --gname YOUR_GROUP
#PJM -L "rscgrp=small1"
#PJM -L "node=1"
#PJM -L "elapse=10:00"
#PJM -S
set -eu
cd "$PJM_O_WORKDIR"
./cnn-pthreads inputs 5 0.01 output-pthreads 12
