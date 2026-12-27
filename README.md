# UMPA-BDF for wideband MIMO–NOMA

This MATLAB example separates 16 MUSA users sharing eight chips and four receive antennas. It compares UMPA-BDF with two ordered MMSE-SIC receivers and their hybrids under identical channels, symbols and noise. The [implementation notes](AUDIT.md) explain the changes from the historical example, the equations and the limits of the comparison.

## Run

Open this directory in MATLAB with Communications Toolbox. The verification environment uses Windows x64, MATLAB R2023b, Communications Toolbox, DSP System Toolbox and Signal Processing Toolbox. MATLAB Coder is unnecessary.

```matlab
testReceiver(false)                   % Pure MATLAB, no binary needed
rng(42,'twister')
runWidebandUplink                     % Plots BER and information metric
results = compareReceivers(10,'matlab') % Paired smoke test, 10 packets per SNR
```

[runWidebandUplink.m](runWidebandUplink.m) uses `Backend = 'auto'`. It selects the native core if MATLAB finds a matching MEX file. Set `Backend = 'matlab'` in that script for a source-only run, including on machines with an incompatible binary. Use `'mex'` to require a native UMPA core. The MMSE filters and front end always use MATLAB.

### Native build and verification

The bundled [umpaCore_mex.mexw64](umpaCore_mex.mexw64) was built on Windows x64 with MATLAB R2023b. It implements the same interface as [ReceiverIterations.m](ReceiverIterations.m). With a compatible C++ compiler, build the [native source](umpaCore.cpp) for your active MATLAB installation as follows. Building replaces the local binary for that platform.

```matlab
which umpaCore_mex -all
testReceiver(true)    % Test a compatible prebuilt file if available
mex -setup C++        % Configure once if needed
buildReceiver
testReceiver(true)    % Require the rebuilt binary
results = compareReceivers(10,'mex')
```

The [Windows workflow](.github/workflows/receiver.yml) tests the shipped MEX first, rebuilds it, tests again and runs the example and the paired comparison with 100 packets per SNR. Download the run artifact for the rebuilt MEX, paired CSV and MAT results.

## Choose a detector

Edit `ReceiverType` in the script or call [simulateMusa](simulateMusa.m) for one SNR.

| Mode | First round | Remaining rounds |
| --- | --- | --- |
| `UMPA` | UMPA-BDF without future decisions | Five UMPA-BDF updates |
| `CMFSIC` | Zero-lag CMF model from thesis Ch. 3 | None |
| `UMPAwCMFSIC` | Zero-lag CMF-SIC | Five SIC-aided updates |
| `MMSESIC` | Full-convolution block LMMSE-SIC | None |
| `UMPAwMMSESIC` | Block LMMSE-SIC | Five SIC-aided updates |

```matlab
% K, Nc, Lc, antennas, M, data symbols, N0, frames, mode, backend
[ber,rate,sicBer] = simulateMusa(16,8,16,4,4,100,0.1,10,'UMPAwMMSESIC','auto');
```

The default sweep uses 4-QAM, 16 taps, 100 data symbols per user, perfect channel knowledge, known boundaries and one realization at each point from 0 to 30 dB in 2 dB steps. Increase `NumberofRealization` for statistical comparisons. `OperationMode = 'BERvLoading'` sweeps 1, 3, ..., 31 users at 30 dB. The packet length stays fixed.

- `ber` and `rate` contain one value per round. `rate` is the symbol metric at s = 1 in bits per user symbol. `sicBer` is NaN when SIC is unused.
- The example plots both curves and overwrites `Data4Lc16N_antenna4.mat` (or `OverloadingData4Lc16N_antenna4.mat` for loading) at the defaults. The script exports the metric plot as FIG and TIFF. The loading sweep also exports BER. Set `saveFigures = false` to skip figure exports.
- `biterrorrateSNR(i,s)` gives BER and `GMISNR(i,s)` gives `rate/Nc` in bits per chip per user. Loading arrays record the final round. The SNR arrays in loading mode contain the final user count only.

## Scope and compatibility

The active path supports synchronous rank-one MUSA. SCMA, genie-aided bounds, channel estimation and coding are outside this example. The [legacy](legacy/) folder preserves the four earlier MEX files for provenance. The new interface uses arrays and returns decisions and log scores. Old cell-array callers and saved user objects require the historical checkout.

## References and credits

- H. A. Şatana, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://open.metu.edu.tr/handle/11511/69234), M.Sc. thesis, Middle East Technical University, 2020.
- H. A. Satana and G. M. Guvensen, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://doi.org/10.1109/VTC2024-Fall63153.2024.10757466), IEEE 100th Vehicular Technology Conference (VTC2024-Fall), 2024, pp. 1–6.

MATLAB example by Hasan Aykut Şatana (ASELSAN / Middle East Technical University). Algorithm by Gökhan Muzaffer Güvensen and Hasan Aykut Şatana. The authors retain copyright in the compiled receiver binaries.
