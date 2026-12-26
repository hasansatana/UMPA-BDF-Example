function MusaPar = Musa(User,realization,MusaPar)
    %MUSA Generate QAM data for each user and update the spreading codebooks.
    % User objects are modified in place. MusaPar is refreshed on realization
    % 1 and every 50th realization, matching the original simulation.
    K = numel(User);
    Nc = User{1}.Nc ;  % Spreading length
    n = User{1}.N;
    M = User{1}.Waveform_Size;
    k = log2(M);
    for user_index_n =1:K

        dataIn = randi([0 1],n*k,1);  % Generate random bits for this user.
        dataInMatrix = reshape(dataIn,length(dataIn)/k,k);
        dataSymbolsIn = bi2de(dataInMatrix);
        User{user_index_n}.Sent_Data_k = dataSymbolsIn;
        dataModG = qammod(dataSymbolsIn,M);
        ak_original{user_index_n} = dataModG;
        all_const_point = qammod(0:M-1,M);
        alfa = sum(abs(all_const_point).^2)/M;

        % Sample a complex spreading sequence and normalize the codebook.
        if(mod(realization,50)==0 || realization ==1)
            m = 3;
            vect = [-ceil(m/2)+1:ceil(m/2)-1];
            sk_book = vect + j*vect';
            sk_book = reshape(sk_book,1,numel(sk_book));
            r = randi([1,m^2],1,Nc);
            for kk=1:Nc
                sk_(kk) = sk_book(r(kk));
            end
            sk{user_index_n} = sk_.';
            beta = sum(abs(sk{user_index_n}).^2);
            sk{user_index_n} = (1/(sqrt(beta)*sqrt(alfa))) * sk{user_index_n};
            User{user_index_n}.Codebook = all_const_point.*sk{user_index_n};
            scaling_factor =  sqrt(1/(sum(sum(abs(User{user_index_n}.Codebook).^2))/M));
            User{user_index_n}.Codebook = scaling_factor.*User{user_index_n}.Codebook ;
        end

    end

    if(mod(realization,50)==0 || realization ==1)
        MusaPar.scodes = sk;
        MusaPar.alfa = alfa;
        MusaPar.constellation = all_const_point;
        MusaPar.ak_original = ak_original;
    end

end
