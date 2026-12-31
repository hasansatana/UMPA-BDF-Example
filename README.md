# UMPA-BDF receiver for wideband MIMO-NOMA

**UMPA-BDF** stands for **Ungerboeck-Type Message Passing Algorithm with Bidirectional Decision Feedback**. This MATLAB implementation includes an optional C++ MEX core.

The default simulation detects **16 users sharing 8 chips per symbol** over a 16-tap channel with four receive antennas. It assumes synchronous, rank-one MUSA spreading, known packet boundaries and perfect channel knowledge.

[Example results](#example-results) · [Quick start](#quick-start) · [Simulation settings](#simulation-settings) · [MEX build](#mex-build) · [Implementation notes](AUDIT.md) · [References](#references-and-credits)

## Example results

**4 RX antennas · 16 users · 8 chips/symbol · 4-QAM · 16 taps · 200% load**

![BER and fixed-s symbol GMI versus Es/N0 for iterations 1 through 6 of UMPA-BDF.](docs/umpa-bdf-ber-gmi.svg)

Each point averages **1,000 frames** (3.2 million uncoded bits). At each Es/N0, all six iterations use the same received frames. The curves for iterations 3–6 often overlap. At 10 dB, BER falls from 4.47% in iteration 1 to 0.466% in iteration 3 and 0.408% in iteration 6.

The lower panel shows the symbol metric for generalized mutual information (GMI) at fixed `s = 1`. Its upper limit is 0.25 bits per chip per user. Mismatched scores can give negative values. The inset shows the full first iteration curve, including the negative estimates from 22 dB onward.

[Measured values and error counts](docs/iterations.csv) · [MATLAB benchmark](benchmarkIterations.m) · [Verified run](https://github.com/hasansatana/UMPA-BDF-Wideband-MIMO-NOMA/actions/runs/53048211128)

<details>
<summary>Reproduce the 0–30 dB sweep</summary>

Run these commands from the repository root with a compatible [MEX build](#mex-build). Use `'matlab'` for the source-only version.

```matlab
results = benchmarkIterations('mex');
writetable(results,'iterations.csv')
```

The benchmark uses MATLAB R2023b with the rebuilt Windows MEX core. It sets `rng(4200 + db,'twister')` at each 2 dB step. Each frame has 100 data symbols per user. Data, channel taps and noise are redrawn every frame. Spreading sequences follow the [codebook generator](generateMusaCodebooks.m), which refreshes them on frame 1 and every 50th frame.

</details>

## Quick start

Open the repository root in MATLAB with Communications Toolbox. This example runs entirely in MATLAB at 10 dB and leaves existing results on disk untouched.

```matlab
testReceiver(false)
rng(42,'twister')
% Users, chips, taps, receive antennas, QAM order, symbols, N0, frames
[ber,rate] = simulateMusa(16,8,16,4,4,100,0.1,1,'UMPA','matlab');
rounds = (1:6).';
disp(table(rounds,ber,rate))
```

Each row shows one receiver round. Compare the first and last rows to see how BER and the information metric change. One frame is enough to check the setup. Use more frames and multiple seeds for performance comparisons.

## Simulation settings

For plots, edit the settings at the top of [runWidebandUplink.m](runWidebandUplink.m), then run the script.

```matlab
rng(42,'twister')
runWidebandUplink
```

| Setting | Default | What it controls |
| --- | --- | --- |
| `OperationMode` | `'BERvSNR'` | Sweeps Es/N0 from 0 to 30 dB in 2 dB steps. Use `'BERvLoading'` for 1, 3, …, 31 users at 30 dB. |
| `NumberofUsers`, `Nc` | 16, 8 | Users and chips per symbol. The default load is K/Nc = 200%. |
| `NAntenna`, `Lc` | 4, 16 | Receive antennas and channel taps. |
| `M`, `N` | 4, 100 | QAM order and data symbols per user per frame. |
| `NumberofRealization` | 1 | Frames averaged at each sweep point. |
| `Backend` | `'auto'` | Uses a MEX file if MATLAB finds one. Select `'matlab'` to force the source implementation or `'mex'` to require the binary. |

**Output files.** The script overwrites `Data4Lc16N_antenna4.mat` or `OverloadingData4Lc16N_antenna4.mat` at the default dimensions. It exports the information plot as FIG and TIFF, plus the BER plot in loading mode. Setting `saveFigures = false` skips figure exports. The MAT file is still written.

### Interpreting the results

| Output | Units | Indexing |
| --- | --- | --- |
| `ber`, `rate` from [simulateMusa](simulateMusa.m) | BER and bits per user symbol | One row per round, averaged over frames |
| `biterrorrateSNR`, `GMISNR` | BER and bits per chip per user (`rate/Nc`) | Round × SNR point |
| `biterrorrateOverloading`, `GMIOverloading` | BER and bits per chip per user | Final round at each load in loading mode |

Despite the `GMI` variable names, [receiverMetrics.m](receiverMetrics.m) evaluates the symbol metric at a fixed **s = 1**. Mismatched scores can give negative values. The simulation does not estimate channel capacity, optimize over s or measure coded throughput. In loading mode, the SNR arrays retain only the last user count.

## MEX build

The bundled [Windows x64 binary](umpaCore_mex.mexw64) was built with MATLAB R2023b. To check a compatible binary, run `testReceiver(true)`. To rebuild for your MATLAB installation, use a supported C++ compiler. The build does not require MATLAB Coder.

```matlab
mex -setup C++
buildReceiver
which umpaCore_mex -all
testReceiver(true)
```

[buildReceiver.m](buildReceiver.m) compiles [umpaCore.cpp](umpaCore.cpp) and replaces the local binary for the active platform. Only the iterative detector runs in C++. The simulation front end stays in MATLAB.

The [Windows workflow](.github/workflows/receiver.yml) uses MATLAB R2023b with Communications Toolbox, DSP System Toolbox and Signal Processing Toolbox. It tests the bundled core when present, rebuilds it, checks agreement with MATLAB and runs the sweep. It also logs 100-frame results at 0, 6, 10 and 14 dB.

## Receiver implementation

1. [generateMusaCodebooks.m](generateMusaCodebooks.m) generates user data and spreading sequences.
2. [simulateMusa.m](simulateMusa.m) combines all users on a shared noisy channel. [musaObservation.m](musaObservation.m) computes matched-filter outputs and Gram matrices for each lag.
3. [ReceiverIterations.m](ReceiverIterations.m) and [umpaCore.cpp](umpaCore.cpp) return decisions and log scores after each round. [testReceiver.m](testReceiver.m) checks the signal model, feedback and metrics, and can compare both implementations.

Both cores use `[dec,scores] = ReceiverIterations(mf,gram,alphabet,N0,rounds)`. Substitute `umpaCore_mex` for the native version. See [implementation notes](AUDIT.md) for array shapes, the update schedule, complexity and differences from the historical receiver.

The [legacy binaries](legacy/) are archived for reference. Keep them off the active MATLAB path. Older cell-array callers and serialized user objects require the corresponding historical checkout.

## TODO

- [ ] Save the random seed and resolved backend alongside each sweep so a run can be repeated.
- [ ] Add a multi-seed benchmark that reports error counts and confidence intervals at each SNR.
- [ ] Run the MATLAB and rebuilt MEX agreement tests on Linux in addition to Windows.

## References and credits

- H. A. Şatana, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://open.metu.edu.tr/handle/11511/69234), M.Sc. thesis, Middle East Technical University, 2020.
- H. A. Satana and G. M. Guvensen, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://doi.org/10.1109/VTC2024-Fall63153.2024.10757466), IEEE 100th Vehicular Technology Conference (VTC2024-Fall), 2024, pp. 1–6.

MATLAB implementation by Hasan Aykut Şatana (ASELSAN / Middle East Technical University). Algorithm by Gökhan Muzaffer Güvensen and Hasan Aykut Şatana. The authors retain copyright in the compiled receiver binaries.
