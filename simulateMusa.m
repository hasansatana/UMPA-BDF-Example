function [ber,rate,mmseBer] = simulateMusa(K,Nc,Lc,A,M,T,N0,frames,mode,backend)
% One SNR, independent channels and data. Mean symbol metric in bits/symbol.
assert(ismember(mode,{'UMPA','MMSESIC','UMPAwMMSESIC','CMFSIC','UMPAwCMFSIC'}));
assert(ismember(backend,{'auto','matlab','mex'}));
assert(isscalar(N0) && isfinite(N0) && N0>0);
assert(all([K,Nc,Lc,A,T,frames]>=1) && log2(M)==round(log2(M)) && M>=2);
if strcmp(backend,'auto')
    useMex = exist('umpaCore_mex','file')==3;
else
    useMex = strcmp(backend,'mex');
end
cmf = contains(mode,'CMFSIC');
aided = startsWith(mode,'UMPAw');
onlySic = ~aided && ~strcmp(mode,'UMPA');
rounds = 6;
if onlySic, rounds = 1; end
ber = zeros(rounds,1);
rate = zeros(rounds,1);
mmseBer = NaN;
if aided || onlySic, mmseBer = 0; end
alphabet = qammod((0:M-1).',M,'UnitAveragePower',true);
D = ceil((Lc+Nc-1)/Nc)-1;
N = T+2*D;
users = cell(K,1);
params = struct();
for u=1:K
    users{u} = UplinkUser(M,Nc,Lc,A);
    users{u}.N = N;
end
for frame=1:frames
    noise = wgn(N*Nc,A,N0,'linear','complex');
    params = generateMusaCodebooks(users,frame,params);
    % After known edge symbols are removed, the data occupy this exact
    % interval, including the last Lc-1 chips of the data convolution.
    rx = noise(D*Nc+(1:T*Nc+Lc-1),:);
    taps = complex(zeros(Lc,A,K));
    chips = complex(zeros(Nc,K));
    truth = zeros(K,T);
    for u=1:K
        taps(:,:,u) = wgn(Lc,A,1,'linear','complex')/sqrt(A*Lc);
        chips(:,u) = users{u}.Codebook(:,1)/alphabet(1);
        truth(u,:) = reshape(users{u}.Sent_Data_k(D+(1:T)),1,T)+1;
        symbols = reshape(alphabet(truth(u,:)),1,T);
        tx = reshape(chips(:,u)*symbols,[],1);
        rx = rx+conv2(tx,taps(:,:,u));
    end
    sic = zeros(M,K,T);
    if aided || onlySic
        if cmf
            [mf,G] = musaObservation(chips,taps,T,rx);
            sic = cmfSic(chips,taps,T,rx,alphabet,N0);
        else
            [mf,G,H,y] = musaObservation(chips,taps,T,rx);
            sic = MMSE_SIC(H,y,alphabet,N0);
        end
        [~,ix] = max(sic,[],1);
        initial = reshape(ix,K,T);
        [e0,r0] = receiverMetrics(initial,sic,truth);
        mmseBer = mmseBer+e0/frames;
    else
        [mf,G] = musaObservation(chips,taps,T,rx);
    end
    if onlySic
        e = e0;
        r = r0;
    else
        if useMex
            [dec,s] = umpaCore_mex(complex(mf),complex(G),complex(alphabet),N0,rounds,sic,aided);
        else
            [dec,s] = ReceiverIterations(mf,G,alphabet,N0,rounds,sic,aided);
        end
        [e,r] = receiverMetrics(dec,s,truth);
    end
    ber = ber+e/frames;
    rate = rate+r/frames;
end
end
