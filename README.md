# UMPA-BDF for wideband MIMO–NOMA

How does a receiver separate signals from 16 users sharing eight spreading chips in a multipath channel? This MATLAB example simulates a single-carrier uplink with four receive antennas. It measures **bit error rate (BER)** and **generalized mutual information (GMI)** across signal-to-noise ratios and receiver iterations.

The example accompanies Hasan Aykut Şatana’s [METU thesis](https://open.metu.edu.tr/handle/11511/69234) and the [IEEE VTC 2024-Fall paper](https://ieeexplore.ieee.org/document/10757466) with Gökhan Muzaffer Güvensen. The research uses Ungerboeck observations for joint equalization and multiuser detection in code-domain NOMA. This repository illustrates the **MUSA + UMPA** path. A default run uses one random realization per SNR point, so its curves are illustrative.

## Run the example

Use 64-bit MATLAB on Windows. The supplied receiver binaries are Windows MEX files (`.mexw64`). The scripts use Communications Toolbox (`wgn`, `qammod`, `bi2de`) and MATLAB Coder (`coder.typeof`). The original MATLAB release is unspecified.

1. Clone or download the repository. Keep the four MATLAB files and MEX binaries together.
2. Open that directory as the MATLAB current folder. Use a fresh session because `runWidebandUplink.m` clears the workspace and closes figures. Existing output files with matching names can be overwritten.
3. Check that the binaries resolve to this folder, then run the entire script.

```matlab
mexext                                  % Expected: mexw64
which CalculateUserCodeCorrelations_mex
which ReceiverIterations_mex
runWidebandUplink
```

If MATLAB reports an invalid MEX file, check the platform, MATLAB release and runtime dependencies. The repository does not include the receiver source needed to rebuild the binaries.

**Updating an older checkout?** The former entry point was `main.m`. Start a fresh run to create `UplinkUser` objects. For saved workspaces containing `User_Class` objects, use the original checkout. The BER and GMI result names are unchanged, but some intermediate variables have new names.

## Read the results

The default configuration uses 16 users, spreading length 8, 4-QAM, 16 channel taps and 100 data symbols before training. The user load is `K/Nc = 2` (200%). The sweep `SNRList = 0:2:30` contains 16 points.

| Workspace variable | How to read it |
| --- | --- |
| `biterrorrateSNR(i,s)` | Mean BER at iteration `i` and SNR index `s` |
| `GMISNR(i,s)` | Mean GMI at the same point, divided by spreading length `Nc` |
| `SNRList(s)` | Symbol energy to noise density ratio in dB |

For example, after a default run, inspect the final iteration across the sweep:

```matlab
table(SNRList(:), biterrorrateSNR(end,:).', GMISNR(end,:).', ...
    'VariableNames', {'EsN0_dB','BER','GMI_per_chip'})
```

The SNR sweep writes `Data4Lc16N_antenna4.mat` and GMI figures in FIG and TIFF format to the current folder. The BER figure is displayed separately. The script does not fix a random seed.

## Change the experiment

Edit the configuration in [runWidebandUplink.m](runWidebandUplink.m) before running it.

| Setting | Default | Effect |
| --- | --- | --- |
| `OperationMode` | `'BERvSNR'` | Use `'BERvLoading'` to vary the number of users. |
| `NumberofUsers` | 16 | Fixed user count in the SNR sweep. |
| `NAntenna`, `Nc`, `Lc` | 4, 8, 16 | Receive antennas, spreading length and channel taps. |
| `NumberofRealization` | 1 | Number of channel and data realizations averaged per SNR. |
| `NumberofRealizationRefreshCodes` | 50 | Correlation refresh interval. [generateMusaCodebooks.m](generateMusaCodebooks.m) independently refreshes codes on realization 1 and every 50th realization. |

**Loading sweep.** The default user range `1:2:32` ends at 31. For each user count the script loops through all SNR values, overwriting the loading entry each time. The saved loading curves therefore show the **last SNR point** (30 dB by default) and the last iteration. The horizontal variable is `Overloading_vector = UserVector./Nc`, even though the BER plot labels it as SNR. The script also increments `N` inside the user-count loop, so packet length grows during this sweep.

## From transmitted symbols to receiver estimates

1. [generateMusaCodebooks.m](generateMusaCodebooks.m) draws bits, maps them to QAM symbols and forms normalized user codebooks.
2. [UplinkUser.m](UplinkUser.m) stores per-user state, builds matched filters and generates correlated noise samples.
3. [runWidebandUplink.m](runWidebandUplink.m) calls `CalculateUserCodeCorrelations_mex`, combines code correlations with channel responses and forms matched-filter observations.
4. `ReceiverIterations_mex` returns BER and GMI by iteration. The script averages these values across realizations.

### Other receiver options

The research covers more configurations than this example implements.

- `ScmaConstellation.m` displays constellation mappings. The SCMA branch in `runWidebandUplink.m` has no signal generator.
- `MMSESIC` and `UMPAwMMSESIC` call `MMSE_SIC`, which is absent from the repository. The included hybrid MEX file alone does not complete this path.
- `UMPAMFB` and `UMPAMU` have no active receiver calls in the supplied script.

## References and credits

- H. A. Şatana, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://open.metu.edu.tr/handle/11511/69234), M.Sc. thesis, Middle East Technical University, 2020.
- H. A. Satana and G. M. Guvensen, [*A Reduced Complexity Generic NOMA MAP Receiver for Wideband MIMO Channels*](https://doi.org/10.1109/VTC2024-Fall63153.2024.10757466), IEEE 100th Vehicular Technology Conference (VTC2024-Fall), 2024, pp. 1–6.

MATLAB example by Hasan Aykut Şatana (ASELSAN / Middle East Technical University). Algorithm by Gökhan Muzaffer Güvensen and Hasan Aykut Şatana. The authors retain copyright in the compiled receiver binaries.
