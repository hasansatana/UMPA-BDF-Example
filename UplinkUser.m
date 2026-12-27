classdef UplinkUser < matlab.System & matlab.system.mixin.Propagates & matlab.system.mixin.Nondirect
    %UPLINKUSER Store per-user waveforms, channel responses and receiver state.
    properties(Access = public, SetObservable, AbortSet)
        Waveform_Size
        N = 1
        G
        V_Matrix
        Constellation_Mapping
        Sent_Data_k
        Guess_Data
        Codeword_k
        MF_Coeff
        Channel_MF_Coeff
        MF_Output_k
        Channel_Response_k
        CombinedMFCoeff
        CNoise_Power = 1;
        Receiver_Noise_Power = 1;
        Noise
        Codebook
        Receiver_Correlated_Noise
        R_mn_ij_
        OneuserReceivedData
        ManualMF
        Observation
        NOMA_samples
        NOMA_symbols
        TransmitData
        Traditional_Channel_Response
        N_cp = 0;
        Receiver_Correlated_NoiseCMF
        Nantenna
        NumberofActiveMultiPathComponent = 0;
        Nc
        Receiver_Correlated_NoiseCMF_SIC = [];
        MMSE_SIC_Guess_Data_k;
        angular_spread_deltal = 10
        steering_vector_u = [];
        ro_coeff = 1;

    end
    methods(Access = public)
        function obj = UplinkUser(M, n, Lc, numAntennas)
            Tc = 1;
            Nc = n;
            lc = Lc;
            L = ceil((lc + Nc -1)/Nc);
            obj.Nantenna = numAntennas;
            obj.Nc = Nc;
            obj.Waveform_Size = M;
        end

        function ConvertSentDataBitstoInteger(obj)
            data = reshape(obj.Sent_Data_k, [log2(obj.Waveform_Size), ceil(obj.N)]);
            data = data';
            data = bi2de(fliplr(data));
            obj.Sent_Data_k = data;

        end

        % Filter antenna noise through the channel and code matched filters.
        function Make_Receiver_Correlated_Noise(obj, lc, Nc)

            for s = 1:obj.Nantenna
                obj.Receiver_Correlated_NoiseCMF(:, s) = conv(obj.Noise(:, s), obj.Channel_MF_Coeff(:, s));
            end
            obj.Receiver_Correlated_NoiseCMF = sum(obj.Receiver_Correlated_NoiseCMF, 2);
            obj.Receiver_Correlated_NoiseCMF_SIC = obj.Receiver_Correlated_NoiseCMF(lc:end);
            for s = 1:size(obj.MF_Coeff, 2)
                obj.Receiver_Correlated_Noise(:, s) = conv(obj.Receiver_Correlated_NoiseCMF, obj.MF_Coeff(:, s));
            end

            % The combined matched filter has lc + Nc - 1 taps (one-based peak index).
            obj.Receiver_Correlated_Noise = obj.Receiver_Correlated_Noise((lc + Nc - 1):end, :);
            obj.Receiver_Correlated_Noise = obj.Receiver_Correlated_Noise(1:Nc:end, :);
        end

        % Construct time-reversed complex conjugates for matched filtering.
        function Make_MFilterCoeff(obj)
            codebookPower = abs(obj.Codebook(:, 1:end)).^2;
            channelPower = abs(obj.Channel_Response_k).^2;
            channelScale = 1./sqrt(sum(channelPower));
            obj.MF_Coeff = flipud(conj(obj.Codebook));
            obj.Channel_MF_Coeff = flipud(conj(obj.Channel_Response_k));
        end

        function Make_Codebook(obj)
            for m = 1:size(obj.Constellation_Mapping, 2)
                obj.Codebook(:, m) = obj.V_Matrix*obj.Constellation_Mapping(:, m);
            end
        end

        % Auxiliary waveform path, separate from the main UMPA loop.
        function ManualMF_outputs(obj)
            TransmitData = obj.Codebook(:, obj.Sent_Data_k(1:end)+1);
            TransmitData = reshape(TransmitData, numel(TransmitData), 1);
            samplesWithPrefix = [TransmitData(end-obj.N_cp+1:end); TransmitData];
            ReceivedData = conv(samplesWithPrefix, obj.Channel_Response_k);
            obj.OneuserReceivedData = ReceivedData;
        end

        function Equalizer(obj, r_MF)
            r_MF = r_MF(obj.Nc+1:end);
            channelSpectrum = diag(fft(obj.Channel_Response_k), numel(r_MF));
            equalizedSpectrum = pinv(channelSpectrum).*r_MF;
            equalizedSamples = ifft(equalizedSpectrum);
            obj.NOMA_samples = equalizedSamples(obj.N_cp+1:end);

            samplesBySymbol = reshape(obj.NOMA_samples, 4, numel(obj.NOMA_samples)/4);

            for k = 1:length(samplesBySymbol)
                for i = 1:16
                    distances(k, i) = norm(samplesBySymbol(:, k)- obj.Codebook(:, i));
                end
                [~, nearestIndex] = min(distances(k, :));
                detectedSymbols(k) = nearestIndex -1;
            end

        end

    end
    events
        DataAssigned
    end
end
