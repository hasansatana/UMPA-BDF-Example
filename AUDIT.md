# Receiver implementation notes

## What was recovered

The March 4, 2020 archive and the corresponding MATLAB sources agreed for the UMPA routine. The ordinary receiver file was last modified on February 12 and ran seven iterations. Other variants used transmitted symbols in the detection loop to study ideal limits. They are unsuitable as practical detectors. The previously distributed six-round MEX has no confirmed source match.

This implementation reconstructs the receiver from its equations and the recovered source. It changes the observation interface, schedule and evaluation. The historical binaries and published figures have no bit-exact equivalence guarantee. Equation numbers below refer to the [METU thesis](https://open.metu.edu.tr/bitstream/handle/11511/69234/index.pdf). Algorithm 1 and Eqs. 11-19 in a same-title manuscript and the VTC 2024 presentation were also consulted. Access to the final [IEEE publication](https://doi.org/10.1109/VTC2024-Fall63153.2024.10757466) was limited to its record.

## Signal model and UMPA-BDF

1. [musaObservation.m](musaObservation.m) implements the observation and correlations in Eqs. 2.5 and 2.8 for rank-one codewords. With channel matrix H and white complex noise of variance N0, the sufficient statistics are H' y and lag blocks of H' H. The simulated observation is the sum of all linear convolutions plus one shared noise field. Known guard waveforms are subtracted analytically. The last Lc-1 chips remain in the data window. This avoids reusing the start symbol's noise and a chip timing offset in the historical simulation.
2. [ReceiverIterations.m](ReceiverIterations.m) and [umpaCore.cpp](umpaCore.cpp) use uniform priors and max-log messages. Eqs. 2.11-2.13 split the unary term, same-user history and pairwise interactions. Eqs. 2.14-2.16 exclude the return message. Each message is shifted by its maximum. The past comes from current decisions, the future bias in Eq. 2.18 uses the preceding round, and the first pass has no future bias.
3. Algorithm 2.1 describes forward and backward user updates. Its printed loops and the archived interleaved implementation leave room for different message ages. Here a full ascending sweep precedes a full descending sweep. Incoming messages from the prior sweep persist until updated. This choice changes finite-round outputs. Cached totals avoid summing over K users for every edge. For fixed lag span D, the main update costs O(I T K^2 (M^2 + M D)) with I rounds. This excludes the front end.
4. The example uses six rounds as discussed on thesis p. 35. Pass a different count to the core for sensitivity tests.

The core takes `[indices,logScores] = ReceiverIterations(mf,gram,a,N0,rounds)`. Use K-by-T matched observations, K-by-K-by-(D+1) Gram blocks, an M-by-1 unit-average-power alphabet, positive N0 and an integer round count. Numerical inputs are full doubles. Indices are one-based K-by-T-by-rounds. Scores have an additional leading alphabet axis. The receiver has no access to transmitted labels.

## Evaluation and checks

[receiverMetrics.m](receiverMetrics.m) implements the s = 1 symbol information estimate of Eq. 4.6 using log-sum-exp. Each contribution equals log2(M) plus the base-two log posterior of the true symbol. Clipping the ratio at M in the recovered source discarded negative contributions and biased the mean upward. The corrected value can be negative for mismatched scores. It is neither optimized over s nor a bitwise coded throughput measure.

[testReceiver.m](testReceiver.m) compares chip convolutions, and Gram lags, checks two-user max-log enumeration, the sign of future feedback, negative information and single-user QPSK at 0 dB. Paired MATLAB/MEX tests require identical decisions and BER, maximum absolute score error below 1e-8 and rate error below 1e-9 on the core cases. These checks cover representative channels, not a proof of convergence or reproduction of every paper result.
