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
if(strcmp(OperationMode,'BERvLoading'))
    MinNumberofUsers = 1;
    MaxNumberofUsers = 32;
    UserIncrement = 2;
    UserVector = MinNumberofUsers:UserIncrement:MaxNumberofUsers;
elseif(strcmp(OperationMode,'BERvSNR'))
    NumberofUsers = 16;
    UserVector = NumberofUsers;
else
    printf('No valid selection can be found.');
end

%% Codebook, channel and frame parameters
NOMACodeSelection = 'MUSA';  % MUSA is the implemented path.
NumberofRealization = 1;  % Realizations per SNR point
NumberofRealizationRefreshCodes = 50;  % Code correlation refresh interval
NAntenna =4;  % Receive antennas
M = 4;  % Constellation size
Nc = 8;  % Spreading length
dm = 2;  % Nonzero SCMA dimensions
Lc = 16 ;  % Channel taps
N = 100;  % Data symbols before training

%% Simulate each user count, SNR and realization
for LoadingIndex = 1:numel(UserVector)

    K = UserVector(LoadingIndex) ;  % Active users. Loading is K/Nc.
    k = 0 ;
    numberofbits = log2(M);
    L = ceil((Lc + Nc -1)/Nc);  % Effective channel length
    N = N + 2*(L-1);  % Include training symbols on both sides.
    SNRCounter = 0;
    User = cell(K,1);
    SNRList = 0:2:30;  % Es/N0 in dB

    for user_index_n=1:K
        User{user_index_n} = User_Class(M,Nc,Lc,NAntenna);
        User{user_index_n}.N = N;
    end

    for SNRdB = SNRList
        SNRCounter = 1+ SNRCounter;
        SNR = 10^(SNRdB/10);
        N0 = 1/SNR;  % Noise power
        BitErrorRate = [];
        biterrorrateMMSE = [];

        for Realization = 1:NumberofRealization
            fprintf('SNRdB = %d dB,  Realization = %d\n',SNRdB,Realization);

            n_k = wgn(N*Nc,NAntenna,N0,'linear','complex');  % Uncorrelated upsampled receiver noise
            r_MF = 0;

            if(strcmp(NOMACodeSelection,'MUSA'))
                MusaParameters = Musa(User,Realization,MusaParameters);
            elseif(strcmp(NOMACodeSelection,'SCMA'))
                % Placeholder only. No SCMA generator is wired into this script.
            end

            for user_index_n=1:K
                power = sqrt(1/NAntenna/Lc);  % Channel scaling per antenna and tap
                User{user_index_n}.Channel_Response_k = power*wgn(Lc,NAntenna,1,'linear','complex');
                User{user_index_n}.Make_MFilterCoeff();
                User{user_index_n}.Noise = n_k;
                User{user_index_n}.Receiver_Correlated_Noise = [];
                User{user_index_n}.Make_Receiver_Correlated_Noise(Lc,Nc);
                r_MF = User{user_index_n}.OneuserReceivedData + r_MF;
            end

            kstart = + L  ;  % First data symbol
            kend = N  - L + 1 ;  % Last data symbol

            for user_index_n=1:K
                User{user_index_n}.Guess_Data = zeros(N,1);
                User{user_index_n}.Guess_Data(1:kstart-1) = User{user_index_n}.Sent_Data_k(1:kstart-1);
                User{user_index_n}.Guess_Data(kend+1:end) = User{user_index_n}.Sent_Data_k(kend+1:end);
                User{user_index_n}.MMSE_SIC_Guess_Data_k = zeros(N,1);
            end
            if(strcmp(ReceiverType,'MMSESIC')||strcmp(ReceiverType,'UMPAwMMSESIC'))
                biterrorrateMMSE_ = MMSE_SIC(User,MusaParameters);
                biterrorrateMMSE(Realization) = biterrorrateMMSE_;
            end

            % Pack user state into the structure expected by the MEX functions.

            for user_index_n=1:K
                UserStr = struct();
                UserStr.Codebook =  User{user_index_n}.Codebook;
                UserStr.Waveform_Size = M;
                UserStr.Lc = Lc;
                UserStr.Nc = Nc;
                UserStr.N = N - 2*(L-1);
                UserStr.L = L;
                UserStr.k_start = kstart;
                UserStr.k_end = kend;
                UserStr.N0 = N0;
                UserStr.Guess_Data = User{user_index_n}.Guess_Data;
                UserStr.Sent_Data_k = User{user_index_n}.Sent_Data_k;
                UserStr.MMSE_SIC_Guess_Data_k = User{user_index_n}.MMSE_SIC_Guess_Data_k;
                UserStrCellArray{user_index_n} = UserStr;
            end

            % Preserve the extra entry used for variable-size code generation.
            UserStrCellArray_type = UserStrCellArray;
            UserStrCellArray_type{K+1} =  UserStr;
            UserStrCellArray_type{K+1}.Codebook = complex(zeros(Nc*6,M*8));
            UserStrCellArray_type{K+1}.Guess_Data = zeros(N+200,1);
            UserStrCellArray_type{K+1}.Sent_Data_k = zeros(N+200,1);
            UserStrCellArray_type{K+1}.MMSE_SIC_Guess_Data_k = zeros(N+200,1);

            if(strcmp(ReceiverType,'UMPA')||strcmp(ReceiverType,'UMPAwMMSESIC')||strcmp(ReceiverType,'UMPAMFB')||strcmp(ReceiverType,'UMPAMU'))
                if(Realization == 1 || mod(Realization,NumberofRealizationRefreshCodes)==0)

                    ARGS = coder.typeof(UserStrCellArray_type,[inf,inf],true);
                    % codegen CalculateUserCodeCorrelations -args ARGS
                    tic
                    fprintf('Correlations are being calculated...\n');
                    Gmnij = CalculateUserCodeCorrelations_mex(UserStrCellArray);
                    fprintf('Correlations are ready...\n');
                    toc
                end

                % Combine code correlations with the current channel responses.
                for user_m = 1:K
                    for user_n = 1:K
                        for l_count = 1:2*L-1  % l_count is the channel tap
                            for waveform_i = 1:M
                                for waveform_j = 1:M
                                    Rmnij{user_m,user_n,l_count}(waveform_i,waveform_j) = trace(User{user_n}.Channel_Response_k'*Gmnij{user_m,user_n,waveform_i,waveform_j,l_count}*User{user_m}.Channel_Response_k);
                                end
                            end
                        end
                    end
                end

                for user = 1:K
                    for k=1:N
                        c  = zeros(M,1);
                        c(User{user}.Sent_Data_k(k)+1) = 1;
                        ckm{user,k} = c;
                    end
                end

                % Form the matched-filter observations and add correlated noise.
                for k= kstart:kend
                    for user_n = 1:K
                        r = 0 ;
                        for user_m = 1:K
                            l_count = 1 ;
                            for l= -L +1 : L-1
                                r = r +  Rmnij{user_m,user_n,l_count}.'*ckm{user_m,k- l};
                                l_count = l_count + 1;
                            end
                        end
                        rnMF{user_n,k} = r ;  % MF output for user n
                        rnMFnoisy{user_n,k} = r + User{user_n}.Receiver_Correlated_Noise(kstart,:).';  % Add the correlated noise sample indexed by kstart.
                        rnMF{user_n,k} =    rnMFnoisy{user_n,k};
                    end
                end

                % Describe input sizes for MATLAB Coder before receiver iteration.
                Rmnij_fake = Rmnij;
                Rmnij_fake{K,K,2*L} = zeros(64*M,64*M);

                if(Realization == 1 && SNRCounter ==1)
                    ARGS_2{1} = coder.typeof(UserStrCellArray_type,[inf,inf],true);
                    ARGS_2{2} = coder.typeof(Rmnij_fake,[],true);
                    ARGS_2{3} = coder.typeof(rnMF,[],true);
                    % codegen ReceiverIterations -args ARGS_2
                end

                % Run the selected receiver on the matched-filter observations.
                if(strcmp(ReceiverType,'UMPA'))
                    [biterrorrateit,GMIit] = ReceiverIterations_mex(UserStrCellArray,Rmnij,rnMF);
                elseif(strcmp(ReceiverType,'UMPAwMMSESIC'))
                    [biterrorrateit,GMIit] = ReceiverIterations_with_MMSESIC_mex(UserStrCellArray,Rmnij,rnMF);
                else
                    printf('There is no such option, neither it is not implemented nor invalid')
                end
                BitErrorRate(:,Realization) = biterrorrateit;
                GMI_realization(:,Realization) = GMIit;
            end
        end

        % Average across realizations for this SNR.
        biterrorrateSNR(:,SNRCounter) = mean(BitErrorRate,2);
        biterrorrateMMSESNR(SNRCounter) = mean(biterrorrateMMSE);
        biterrorrateOverloading(LoadingIndex) = biterrorrateSNR(end,SNRCounter);
        if(strcmp(ReceiverType,'UMPA')||strcmp(ReceiverType,'UMPAwMMSESIC')||strcmp(ReceiverType,'UMPAMFB')||strcmp(ReceiverType,'UMPAMU'))
            GMISNR(:,SNRCounter) = mean(GMI_realization,2)/Nc;
            GMIOverloading(LoadingIndex) = GMISNR(end,SNRCounter) ;
        end
    end
end

%% Plot results and save the workspace
iteration=6;
if(strcmp(OperationMode,'BERvSNR'))
    if(strcmp(ReceiverType,'UMPAMU')) iteration= 5; end
    if(strcmp(ReceiverType,'UMPAMFB')) iteration= 1; end

    % Plot normalized GMI for each iteration.
    figure;
    for i =1:iteration
        plot(SNRList,GMISNR(i,:))
        title(['GMI-SNR-M',num2str(M),'Lc',num2str(Lc),'N-antenna',num2str(NAntenna)])
        xlabel('E_s/N_0 (dB)')
        ylabel('Average Uncoded Data Rate per User')
        grid minor
        hold on
    end
    saveas(gcf,['GMI_SNR_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'fig.fig'])
    saveas(gcf,['GMI_SNR_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'tif.tif'])

    savestring = ['Data',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'.mat'];
    save(savestring);

    % Display the BER curves.
    figure
    hold on
    if(strcmp(ReceiverType,'MMSESIC')||strcmp(ReceiverType,'UMPAwMMSESIC'))
        semilogy(SNRList,biterrorrateMMSESNR)
    end

    if(strcmp(ReceiverType,'UMPA')||strcmp(ReceiverType,'UMPAwMMSESIC')|| strcmp(ReceiverType,'UMPAMFB')||strcmp(ReceiverType,'UMPAMU'))
        semilogy(SNRList,biterrorrateSNR)
    end

    xlabel('E_s/N_0 (dB)')
    ylabel('BER')
    title(['BER',num2str(M),'Lc',num2str(Lc),'N-antenna',num2str(NAntenna)])
    grid minor

end

% Loading curves use the final SNR and final receiver iteration.
if(strcmp(OperationMode,'BERvLoading'))
    Overloading_vector = UserVector./Nc;
    figure;
    plot(Overloading_vector,GMIOverloading)
    title(['GMI-SNR-M',num2str(M),'Lc',num2str(Lc),'N-antenna',num2str(NAntenna),'.mat'])
    grid minor
    saveas(gcf,['GMI_Overloading_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'fig.fig'])
    saveas(gcf,['GMI_Overloading_SNR_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'tif.tif'])
    savestring = ['OverloadingData',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'.mat'];
    save(savestring);

    figure;
    semilogy(Overloading_vector,biterrorrateOverloading)
    xlabel('Es/N0 (dB)')
    ylabel('BER')
    title(['BER',num2str(M),'Lc',num2str(Lc),'N-antenna',num2str(NAntenna)])
    grid minor
    saveas(gcf,['FigSNR_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'.fig'])
    saveas(gcf,['TiffSNR_M',num2str(M),'Lc',num2str(Lc),'N_antenna',num2str(NAntenna),'.tif'])
end
