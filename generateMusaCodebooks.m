function params = generateMusaCodebooks(users, realization, params)
    %GENERATEMUSACODEBOOKS Generate QAM data for each user and update the spreading codebooks.
    % User objects are modified in place. params is refreshed on realization
    % 1 and every 50th realization, matching the original simulation.
    K = numel(users);
    Nc = users{1}.Nc;  % Spreading length
    numSymbols = users{1}.N;
    M = users{1}.Waveform_Size;
    bitsPerSymbol = log2(M);
    for userIndex = 1:K

        bits = randi([0 1], numSymbols*bitsPerSymbol, 1);  % Generate random bits for this user.
        bitsBySymbol = reshape(bits, length(bits)/bitsPerSymbol, bitsPerSymbol);
        symbolIndices = bi2de(bitsBySymbol);
        users{userIndex}.Sent_Data_k = symbolIndices;
        qamSymbols = qammod(symbolIndices, M);
        userSymbols{userIndex} = qamSymbols;
        qamPoints = qammod(0:M-1, M);
        meanSymbolEnergy = sum(abs(qamPoints).^2)/M;

        % Sample a complex spreading sequence and normalize the codebook.
        if (mod(realization, 50) == 0 || realization == 1)
            gridSize = 3;
            levels = [-ceil(gridSize/2)+1:ceil(gridSize/2)-1];
            chipAlphabet = levels + j*levels';
            chipAlphabet = reshape(chipAlphabet, 1, numel(chipAlphabet));
            chipIndices = randi([1, gridSize^2], 1, Nc);
            while ~any(chipAlphabet(chipIndices))
                chipIndices = randi([1, gridSize^2], 1, Nc);
            end
            for chipIndex = 1:Nc
                sequence(chipIndex) = chipAlphabet(chipIndices(chipIndex));
            end
            spreadingCodes{userIndex} = sequence.';
            sequenceEnergy = sum(abs(spreadingCodes{userIndex}).^2);
            spreadingCodes{userIndex} = (1/(sqrt(sequenceEnergy)*sqrt(meanSymbolEnergy))) * spreadingCodes{userIndex};
            users{userIndex}.Codebook = qamPoints.*spreadingCodes{userIndex};
            codebookScale = sqrt(1/(sum(sum(abs(users{userIndex}.Codebook).^2))/M));
            users{userIndex}.Codebook = codebookScale.*users{userIndex}.Codebook;
        end

    end

    if (mod(realization, 50) == 0 || realization == 1)
        params.scodes = spreadingCodes;
        params.alfa = meanSymbolEnergy;
        params.constellation = qamPoints;
        params.ak_original = userSymbols;
    end

end
