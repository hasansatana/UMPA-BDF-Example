function noiseFactorial(seed, group)
% Four matched conditions: original, symbol only, alignment only, both.
% Example: noiseFactorial(42,0). Groups 0..3 interleave the Es/N0 points.
validateattributes(group,{'numeric'},{'scalar','integer','>=',0,'<=',3});
points = 2*group:8:30;
runs = cell(1,4);
if license('test','Distrib_Computing_Toolbox')
    try
        parpool('local',4);
    catch err
        warning('%s',err.message);
    end
end
workers = 0;
if ~isempty(ver('parallel')) && ~isempty(gcp('nocreate'))
    workers = 4;
end
parfor (ii = 1:4, workers)
    runs{ii} = onePoint(seed,points(ii));
end
results = cat(1,runs{:});
assert(isequal(size(results),[800,51]));
assert(all(isfinite(results(:))));
writematrix(results,sprintf('noise_%d_%d.csv',seed,group));
end

function results = onePoint(seed,SNRdB)
% Reset for each SNR so the channel, symbols and unit noise are paired.
rng(seed,'twister');
K = 16; Nc = 8; Lc = 16; M = 4; NAntenna = 4;
L = ceil((Lc + Nc - 1)/Nc);
N = 100 + 2*(L-1);
N0 = 1/10^(SNRdB/10);
User = cell(K,1);
UserStrCellArray = cell(1,K);
MusaParameters = struct();
results = zeros(200,51);
for userIndex = 1:K
    User{userIndex} = UplinkUser(M, Nc, Lc, NAntenna);
    User{userIndex}.N = N;
end

for Realization = 1:200
    antennaNoise = wgn(N*Nc, NAntenna, N0, 'linear', 'complex');  % Uncorrelated upsampled receiver noise
    MusaParameters = generateMusaCodebooks(User, Realization, MusaParameters);
    for userIndex = 1:K
        channelScale = sqrt(1/NAntenna/Lc);  % Channel scaling per antenna and tap
        User{userIndex}.Channel_Response_k = channelScale*wgn(Lc, NAntenna, 1, 'linear', 'complex');
        User{userIndex}.Make_MFilterCoeff();
        User{userIndex}.Noise = antennaNoise;
        User{userIndex}.Receiver_Correlated_Noise = [];
        User{userIndex}.Make_Receiver_Correlated_Noise(Lc, Nc);
    end
    firstDataIndex = +L;  % First data symbol
    lastDataIndex = N - L + 1;  % Last data symbol

    for userIndex = 1:K
        User{userIndex}.Guess_Data = zeros(N, 1);
        User{userIndex}.Guess_Data(1:firstDataIndex-1) = User{userIndex}.Sent_Data_k(1:firstDataIndex-1);
        User{userIndex}.Guess_Data(lastDataIndex+1:end) = User{userIndex}.Sent_Data_k(lastDataIndex+1:end);
        User{userIndex}.MMSE_SIC_Guess_Data_k = zeros(N, 1);
    end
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

    if Realization == 1 || mod(Realization,50) == 0
        Gmnij = CalculateUserCodeCorrelations_mex(UserStrCellArray);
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

    % Vectorize over time only. Preserve the order of the user and lag sums.
    ks = firstDataIndex:lastDataIndex;
    samples = cell(K,lastDataIndex,4);
    for userN = 1:K
        signal = zeros(M,numel(ks));
        for userM = 1:K
            for lag = 1-L:L-1
                indices = User{userM}.Sent_Data_k(ks-lag)+1;
                signal = signal + Rmnij{userM,userN,lag+L}(indices,:).';
            end
        end
        u = User{userN};
        aligned = u.Receiver_Correlated_Noise(ks,:).';
        late = zeros(size(aligned));
        for m = 1:M
            filtered = conv(u.Receiver_Correlated_NoiseCMF,u.MF_Coeff(:,m));
            idx = lcIndex(Lc,Nc,ks);
            assert(isequal(filtered(idx(:)),aligned(m,:).'));
            late(m,:) = filtered(idx(:)+1).';
        end
        samples(userN,ks,1) = num2cell(signal + late(:,1),1);
        samples(userN,ks,2) = num2cell(signal + late,1);
        samples(userN,ks,3) = num2cell(signal + aligned(:,1),1);
        samples(userN,ks,4) = num2cell(signal + aligned,1);
    end
    % Each row contains seed, Es/N0, packet, then six BER and six GMI
    % entries per condition. GMI is normalized to bits/chip/user.
    results(Realization,1:3) = [seed SNRdB Realization];
    for variant = 1:4
        rnMF = samples(:,:,variant);
        evalc('[ber,gmi] = ReceiverIterations_mex(UserStrCellArray,Rmnij,rnMF);');
        results(Realization,3+12*(variant-1)+(1:12)) = [ber(:).' gmi(:).'/Nc];
    end
    if mod(Realization,25)==0
        fprintf('Seed %d, Es/N0 %d dB, packet %d/200\n',seed,SNRdB,Realization);
    end
end
end

function idx = lcIndex(Lc,Nc,ks)
idx = Lc + Nc - 1 + (ks-1)*Nc;
end
