function pilotControls
% Physical received waveform. Isolated pilots have a separate, fully observed tail.
% Separate pilot stream. First 20 data frames per seed match the noise study.
for seed=[42 137 2024 7919 31415]
    results=[];
    for db=[6 12 18]
        results=[results; onePoint(seed,db)];
        fprintf('Seed %d completed %d dB\n',seed,db);
    end
    assert(isequal(size(results),[180 10]) && all(isfinite(results(:))));
    writematrix(results,sprintf('pilot_%d.csv',seed));
end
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
results = zeros(60,10);
for userIndex = 1:K
    User{userIndex} = UplinkUser(M, Nc, Lc, NAntenna);
    User{userIndex}.N = N;
end


pilotStream=RandStream('mt19937ar','Seed',seed+890003);
ks=3:102;
A=NAntenna;
T=numel(ks);
alphabet=qammod(0:3,4)/sqrt(2);
S=Nc+Lc-1;
rows=(1:S*A).' + repelem((ks-1)*Nc*A,K);
cols=repmat(1:K*T,S*A,1);
for Realization=1:20
    antennaNoise=wgn(N*Nc,A,N0,'linear','complex');
    MusaParameters=generateMusaCodebooks(User,Realization,MusaParameters);
    trueH=zeros(K*Lc,A);
    X=zeros(K,N);
    g=zeros(Nc,K);
    for u=1:K
        trueH((u-1)*Lc+(1:Lc),:)=sqrt(1/A/Lc)*wgn(Lc,A,1,'linear','complex');
        X(u,:)=alphabet(1+User{u}.Sent_Data_k);
        g(:,u)=User{u}.Codebook(:,1)/alphabet(1);
    end
    z=X(:,ks);
    x=z(:);
    y=antennaNoise+waveform(g,trueH,X,Lc);
    pilotData=alphabet(1+randi(pilotStream,[0 3],K,64));
    wp=sqrt(N0/2)*(randn(pilotStream,64*Nc+Lc-1,A)+1i*randn(pilotStream,64*Nc+Lc-1,A));
    firstDataIndex=L;
    lastDataIndex=N-L+1;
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

    for mode=1:3
        P=[0 32 64];
        p=P(mode);
        if p==0
            est=trueH;
        else
            Phi=zeros(Nc*p+Lc-1,K*Lc);
            for u=1:K
                chips=reshape(g(:,u)*pilotData(u,1:p),[],1);
                for delay=1:Lc
                    Phi(delay-1+(1:numel(chips)),(u-1)*Lc+delay)=chips;
                end
            end
            yp=Phi*trueH+wp(1:size(Phi,1),:);
            est=(Phi'*Phi+A*Lc*N0*eye(K*Lc))\(Phi'*yp);
        end
        nmse=norm(est-trueH,'fro')^2/norm(trueH,'fro')^2;
        B=zeros(S*A,K);
        rnMF=cell(K,lastDataIndex);
        for u=1:K
            h=est((u-1)*Lc+(1:Lc),:);
            User{u}.Channel_Response_k=h;
            User{u}.Make_MFilterCoeff();
            User{u}.Noise=y;
            User{u}.Receiver_Correlated_Noise=[];
            User{u}.Make_Receiver_Correlated_Noise(Lc,Nc);
            rnMF(u,ks)=num2cell(User{u}.Receiver_Correlated_Noise(ks,:).',1);
            B(:,u)=reshape(conv2(h,g(:,u)).',[],1);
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


        % Check the assumed signal correlation convention on a noiseless frame.
        mismatch=0;
        if Realization==1
            yh=waveform(g,est,X,Lc);
            for u=1:K
                User{u}.Noise=yh;
                User{u}.Receiver_Correlated_Noise=[];
                User{u}.Make_Receiver_Correlated_Noise(Lc,Nc);
                mf=User{u}.Receiver_Correlated_Noise(ks,:).';
                v=zeros(M,T);
                for m=1:K
                    for l=1-L:L-1
                        v=v+Rmnij{m,u,l+L}(User{m}.Sent_Data_k(ks-l)+1,:).';
                    end
                end
                mismatch=max(mismatch,max(abs(v(:)-mf(:))));
            end
        end
        evalc('[ber,gmi]=ReceiverIterations_mex(UserStrCellArray,Rmnij,rnMF);');
        guard=X;
        guard(:,ks)=0;
        yy=y-waveform(g,est,guard,Lc);
        vals=repmat(B,1,T);
        H=sparse(rows(:),cols(:),vals(:),N*Nc*A,T*K);
        zz=(H'*H+N0*speye(K*T))\(H'*reshape(yy.',[],1));
        lin=mean((real(zz).*real(x)<0)+(imag(zz).*imag(x)<0))/2;
        results(3*(Realization-1)+mode,:)=[seed SNRdB Realization p nmse ber(end) gmi(end)/Nc lin mismatch ber(1)];
    end
end
end

function y=waveform(g,h,X,Lc)
[K,N]=size(X);
Nc=size(g,1);
y=zeros(Nc*N,size(h,2));
for u=1:K
    chips=reshape(g(:,u)*X(u,:),[],1);
    z=conv2(chips,h((u-1)*Lc+(1:Lc),:));
    y=y+z(1:Nc*N,:);
end
end
