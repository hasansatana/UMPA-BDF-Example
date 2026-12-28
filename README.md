# UMPA-BDF for wideband MIMO–NOMA

This MATLAB example separates 16 MUSA users sharing eight chips and four receive antennas. The receiver uses UMPA-BDF. The [implementation notes](AUDIT.md) describe the equations, update schedule and performance metrics.

## Run

Open this directory in MATLAB with Communications Toolbox. The verification environment uses Windows x64, MATLAB R2023b, Communications Toolbox, DSP System Toolbox and Signal Processing Toolbox. MATLAB Coder is unnecessary.

```matlab
testReceiver(false)                   % Pure MATLAB, no binary needed
rng(42,'twister')
runWidebandUplink                     % Plots BER and information metric
```

[runWidebandUplink.m](runWidebandUplink.m) uses `Backend = 'auto'`. It selects the native core if MATLAB finds a matching MEX file. Set `Backend = 'matlab'` in that script for a source-only run, including on machines with an incompatible binary. Use `'mex'` to require a native UMPA core. The simulation front end always uses MATLAB.

### Native build and verification

The bundled [umpaCore_mex.mexw64](umpaCore_mex.mexw64) was built on Windows x64 with MATLAB R2023b. It implements the same interface as [ReceiverIterations.m](ReceiverIterations.m). With a compatible C++ compiler, build the [native source](umpaCore.cpp) for your active MATLAB installation as follows. Building replaces the local binary for that platform.

```matlab
which umpaCore_mex -all
testReceiver(true)    % Test a compatible prebuilt file if available
mex -setup C++        % Configure once if needed
buildReceiver
testReceiver(true)    % Require the rebuilt binary
```

The [Windows workflow](.github/workflows/receiver.yml) tests the MATLAB implementation and any bundled Windows binary, rebuilds the MEX, verifies agreement and runs the example. It also reports UMPA-BDF results for 100 packets each at 0, 6, 10 and 14 dB.

## Simulate one SNR

Call [simulateMusa](simulateMusa.m) with the following parameters.

```matlab
% K, Nc, Lc, antennas, M, data symbols, N0, frames, receiver, backend
[ber,rate] = simulateMusa(16,8,16,4,4,100,0.1,10,'UMPA','auto');
```

The default sweep uses 4-QAM, 16 taps, 100 data symbols per user, perfect channel knowledge, known boundaries and one realization at each point from 0 to 30 dB in 2 dB steps. Increase `NumberofRealization` for statistical comparisons. `OperationMode = 'BERvLoading'` sweeps 1, 3, ..., 31 users at 30 dB. The packet length stays fixed.

- `ber` and `rate` contain one value per round. `rate` is the symbol metric at s = 1 in bits per user symbol.
- The example plots both curves and overwrites `Data4Lc16N_antenna4.mat` (or `OverloadingData4Lc16N_antenna4.mat` for loading) at the defaults. The script exports the metric plot as FIG and TIFF. The loading sweep also exports BER. Set `saveFigures = false` to skip figure exports.
- `biterrorrateSNR(i,s)` gives BER and `GMISNR(i,s)` gives `rate/Nc` in bits per chip per user. Loading arrays record the final round. The SNR arrays in loading mode contain the final user count only.

## Scope and compatibility

The active path supports synchronous rank-one MUSA. Genie-aided bounds, channel estimation and coding are outside this example. The [legacy](legacy/) folder preserves the original UMPA core and its two correlation helpers for provenance. Both cores now take five inputs and return decisions and log scores. Update any direct calls to use `[dec,scores] = ReceiverIterations(mf,gram,alphabet,N0,rounds)` or the same arguments with `umpaCore_mex`. Replace any older local binary when updating the sources. Old cell-array callers and saved user objects require the historical checkout.

## References and credits

- H. A. Şatana, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://open.metu.edu.tr/handle/11511/69234), M.Sc. thesis, Middle East Technical University, 2020.
- H. A. Satana and G. M. Guvensen, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://doi.org/10.1109/VTC2024-Fall63153.2024.10757466), IEEE 100th Vehicular Technology Conference (VTC2024-Fall), 2024, pp. 1–6.

MATLAB example by Hasan Aykut Şatana (ASELSAN / Middle East Technical University). Algorithm by Gökhan Muzaffer Güvensen and Hasan Aykut Şatana. The authors retain copyright in the compiled receiver binaries.
