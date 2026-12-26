% UMPA-BDF simulation for a wideband multiuser MIMO uplink.
% Author: Hasan Aykut Satana / ASELSAN / Middle East Technical University
% Algorithm: Dr. Gokhan Muzaffer Guvensen and Hasan Aykut Satana
% The authors retain copyright in the compiled receivers.
% Run the complete script. See README.md for dependencies and limitations.

%% Initialize the MATLAB session
clear all
close all

%% Receiver and sweep
% The supplied example uses UMPA with MUSA. Other branches are incomplete.
% BERvSNR fixes K. BERvLoading sweeps K and records the last SNR point.
ReceiverType = 'UMPA';
OperationMode = 'BERvSNR';
MusaParameters = struct();
if (strcmp(OperationMode, 'BERvLoading'))
    MinNumberofUsers = 1;
    MaxNumberofUsers = 32;
    UserIncrement = 2;
    UserVector = MinNumberofUsers:UserIncrement:MaxNumberofUsers;
elseif (strcmp(OperationMode, 'BERvSNR'))
    NumberofUsers = 16;
    UserVector = NumberofUsers;
else
    printf('No valid selection can be found.');
end

%% Codebook, channel and frame parameters
NOMACodeSelection = 'MUSA';  % MUSA is the implemented path.
NumberofRealization = 1;  % Realizations per SNR point
NumberofRealizationRefreshCodes = 50;  % Code correlation refresh interval
NAntenna = 4;  % Receive antennas
M = 4;  % Constellation size
Nc = 8;  % Spreading length
dm = 2;  % Nonzero SCMA dimensions
Lc = 16;  % Channel taps
N = 100;  % Data symbols before training

%% Simulate each user count, SNR and realization
for LoadingIndex = 1:numel(UserVector)

    K = UserVector(LoadingIndex);  % Active users. Loading is K/Nc.
    k = 0;
    bitsPerSymbol = log2(M);
    L = ceil((Lc + Nc -1)/Nc);  % Effective channel length
    N = N + 2*(L-1);  % Include training symbols on both sides.
    snrIndex = 0;
    User = cell(K, 1);
    SNRList = 0:2:30;  % Es/N0 in dB

    for userIndex = 1:K
        User{userIndex} = UplinkUser(M, Nc, Lc, NAntenna);
        User{userIndex}.N = N;
    end

    for SNRdB = SNRList
        snrIndex = 1 + snrIndex;
        SNR = 10^(SNRdB/10);
        N0 = 1/SNR;  % Noise power
        BitErrorRate = [];
        biterrorrateMMSE = [];

        for Realization = 1:NumberofRealization
            fprintf('SNRdB = %d dB,  Realization = %d\n', SNRdB,  Realization);

            antennaNoise = wgn(N*Nc, NAntenna, N0, 'linear', 'complex');  % Uncorrelated upsampled receiver noise
            r_MF = 0;

            if (strcmp(NOMACodeSelection, 'MUSA'))
                MusaParameters = generateMusaCodebooks(User, Realization, MusaParameters);
            elseif (strcmp(NOMACodeSelection, 'SCMA'))
                % Placeholder only. No SCMA generator is wired into this script.
            end

            for userIndex = 1:K
                channelScale = sqrt(1/NAntenna/Lc);  % Channel scaling per antenna and tap
                User{userIndex}.Channel_Response_k = channelScale*wgn(Lc, NAntenna, 1, 'linear', 'complex');
                User{userIndex}.Make_MFilterCoeff();
                User{userIndex}.Noise = antennaNoise;
                User{userIndex}.Receiver_Correlated_Noise = [];
                User{userIndex}.Make_Receiver_Correlated_Noise(Lc, Nc);
                r_MF = User{userIndex}.OneuserReceivedData + r_MF;
            end

            firstDataIndex = +L;  % First data symbol
            lastDataIndex = N - L + 1;  % Last data symbol

            for userIndex = 1:K
                User{userIndex}.Guess_Data = zeros(N, 1);
                User{userIndex}.Guess_Data(1:firstDataIndex-1) = User{userIndex}.Sent_Data_k(1:firstDataIndex-1);
                User{userIndex}.Guess_Data(lastDataIndex+1:end) = User{userIndex}.Sent_Data_k(lastDataIndex+1:end);
                User{userIndex}.MMSE_SIC_Guess_Data_k = zeros(N, 1);
            end
            if (strcmp(ReceiverType, 'MMSESIC') || strcmp(ReceiverType, 'UMPAwMMSESIC'))
                mmseBer = MMSE_SIC(User, MusaParameters);
                biterrorrateMMSE(Realization) = mmseBer;
            end

            % Pack user state into the structure expected by the MEX functions.

            for userIndex = 1:K
                UserStr = struct();
                UserStr.Codebook = User{userIndex}.Codebook;
                UserStr.Waveform_Size = M;
                UserStr.Lc = Lc;
                UserStr.Nc = Nc;
                UserStr.N = N - 2*(L-1);
                UserStr.L = L;
                UserStr.k_start = firstDataIndex;
                UserStr.k_end = lastDataIndex;
                UserStr.N0 = N0;
                UserStr.Guess_Data = User{userIndex}.Guess_Data;
                UserStr.Sent_Data_k = User{userIndex}.Sent_Data_k;
                UserStr.MMSE_SIC_Guess_Data_k = User{userIndex}.MMSE_SIC_Guess_Data_k;
                UserStrCellArray{userIndex} = UserStr;
            end

            % Preserve the extra entry used for variable-size code generation.
            userTypeSample = UserStrCellArray;
            userTypeSample{K+1} = UserStr;
            userTypeSample{K+1}.Codebook = complex(zeros(Nc*6, M*8));
            userTypeSample{K+1}.Guess_Data = zeros(N+200, 1);
            userTypeSample{K+1}.Sent_Data_k = zeros(N+200, 1);
            userTypeSample{K+1}.MMSE_SIC_Guess_Data_k = zeros(N+200, 1);

            if (strcmp(ReceiverType, 'UMPA') || ...
                    strcmp(ReceiverType, 'UMPAwMMSESIC') || ...
                    strcmp(ReceiverType, 'UMPAMFB') || ...
                    strcmp(ReceiverType, 'UMPAMU'))
                if (Realization == 1 || mod(Realization, NumberofRealizationRefreshCodes) == 0)

                    ARGS = coder.typeof(userTypeSample, [inf, inf], true);
                    % codegen CalculateUserCodeCorrelations -args ARGS
                    tic
                    fprintf('Correlations are being calculated...\n');
                    Gmnij = CalculateUserCodeCorrelations_mex(UserStrCellArray);
                    fprintf('Correlations are ready...\n');
                    toc
                end

                % Combine code correlations with the current channel responses.
                for userM = 1:K
                    for userN = 1:K
                        for lagIndex = 1:2*L-1  % Channel lag
                            for waveformI = 1:M
                                for waveformJ = 1:M
                                    Rmnij{userM, userN, lagIndex}(waveformI, waveformJ) = ...
                                        trace(User{userN}.Channel_Response_k' * ...
                                        Gmnij{userM, userN, waveformI, waveformJ, lagIndex} * ...
                                        User{userM}.Channel_Response_k);
                                end
                            end
                        end
                    end
                end

                for user = 1:K
                    for k = 1:N
                        indicator = zeros(M, 1);
                        indicator(User{user}.Sent_Data_k(k)+1) = 1;
                        symbolIndicators{user, k} = indicator;
                    end
                end

                % Form the matched-filter observations and add correlated noise.
                for k = firstDataIndex:lastDataIndex
                    for userN = 1:K
                        observation = 0;
                        for userM = 1:K
                            lagIndex = 1;
                            for l = -L +1 : L-1
                                observation = observation +  Rmnij{userM, userN, lagIndex}.'*symbolIndicators{userM, k - l};
                                lagIndex = lagIndex + 1;
                            end
                        end
                        rnMF{userN, k} = observation;  % MF output for user n
                        rnMFnoisy{userN, k} = observation + User{userN}.Receiver_Correlated_Noise(firstDataIndex, :).';  % Add the correlated noise sample indexed by firstDataIndex.
                        rnMF{userN, k} = rnMFnoisy{userN, k};
                    end
                end

                % Describe input sizes for MATLAB Coder before receiver iteration.
                correlationTypeSample = Rmnij;
                correlationTypeSample{K, K, 2*L} = zeros(64*M, 64*M);

                if (Realization == 1 && snrIndex == 1)
                    ARGS_2{1} = coder.typeof(userTypeSample, [inf, inf], true);
                    ARGS_2{2} = coder.typeof(correlationTypeSample, [], true);
                    ARGS_2{3} = coder.typeof(rnMF, [], true);
                    % codegen ReceiverIterations -args ARGS_2
                end

                % Run the selected receiver on the matched-filter observations.
                if (strcmp(ReceiverType, 'UMPA'))
                    [berByIteration, gmiByIteration] = ReceiverIterations_mex(UserStrCellArray, Rmnij, rnMF);
                elseif (strcmp(ReceiverType, 'UMPAwMMSESIC'))
                    [berByIteration, gmiByIteration] = ReceiverIterations_with_MMSESIC_mex(UserStrCellArray, Rmnij, rnMF);
                else
                    printf('There is no such option, neither it is not implemented nor invalid')
                end
                BitErrorRate(:, Realization) = berByIteration;
                GMI_realization(:, Realization) = gmiByIteration;
            end
        end

        % Average across realizations for this SNR.
        biterrorrateSNR(:, snrIndex) = mean(BitErrorRate, 2);
        biterrorrateMMSESNR(snrIndex) = mean(biterrorrateMMSE);
        biterrorrateOverloading(LoadingIndex) = biterrorrateSNR(end, snrIndex);
        if (strcmp(ReceiverType, 'UMPA') || ...
                strcmp(ReceiverType, 'UMPAwMMSESIC') || ...
                strcmp(ReceiverType, 'UMPAMFB') || ...
                strcmp(ReceiverType, 'UMPAMU'))
            GMISNR(:, snrIndex) = mean(GMI_realization, 2)/Nc;
            GMIOverloading(LoadingIndex) = GMISNR(end, snrIndex);
        end
    end
end

%% Plot results and save the workspace
iteration = 6;
if (strcmp(OperationMode, 'BERvSNR'))
    if (strcmp(ReceiverType, 'UMPAMU')) iteration = 5; end
    if (strcmp(ReceiverType, 'UMPAMFB')) iteration = 1; end

    % Plot normalized GMI for each iteration.
    figure;
    for i = 1:iteration
        plot(SNRList, GMISNR(i, :))
        title(['GMI-SNR-M', num2str(M), 'Lc', num2str(Lc), 'N-antenna', num2str(NAntenna)])
        xlabel('E_s/N_0 (dB)')
        ylabel('Average Uncoded Data Rate per User')
        grid minor
        hold on
    end
    saveas(gcf, ['GMI_SNR_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), 'fig.fig'])
    saveas(gcf, ['GMI_SNR_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), 'tif.tif'])

    outputFile = ['Data', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), '.mat'];
    save(outputFile);

    % Display the BER curves.
    figure
    hold on
    if (strcmp(ReceiverType, 'MMSESIC') || strcmp(ReceiverType, 'UMPAwMMSESIC'))
        semilogy(SNRList, biterrorrateMMSESNR)
    end

    if (strcmp(ReceiverType, 'UMPA') || ...
            strcmp(ReceiverType, 'UMPAwMMSESIC') || ...
            strcmp(ReceiverType, 'UMPAMFB') || ...
            strcmp(ReceiverType, 'UMPAMU'))
        semilogy(SNRList, biterrorrateSNR)
    end

    xlabel('E_s/N_0 (dB)')
    ylabel('BER')
    title(['BER', num2str(M), 'Lc', num2str(Lc), 'N-antenna', num2str(NAntenna)])
    grid minor

end

% Loading curves use the final SNR and final receiver iteration.
if (strcmp(OperationMode, 'BERvLoading'))
    Overloading_vector = UserVector./Nc;
    figure;
    plot(Overloading_vector, GMIOverloading)
    title(['GMI-SNR-M', num2str(M), 'Lc', num2str(Lc), 'N-antenna', num2str(NAntenna), '.mat'])
    grid minor
    saveas(gcf, ['GMI_Overloading_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), 'fig.fig'])
    saveas(gcf, ['GMI_Overloading_SNR_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), 'tif.tif'])
    outputFile = ['OverloadingData', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), '.mat'];
    save(outputFile);

    figure;
    semilogy(Overloading_vector, biterrorrateOverloading)
    xlabel('Es/N0 (dB)')
    ylabel('BER')
    title(['BER', num2str(M), 'Lc', num2str(Lc), 'N-antenna', num2str(NAntenna)])
    grid minor
    saveas(gcf, ['FigSNR_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), '.fig'])
    saveas(gcf, ['TiffSNR_M', num2str(M), 'Lc', num2str(Lc), 'N_antenna', num2str(NAntenna), '.tif'])
end
