function linearControls
% Reproduce the paired MUSA draws using unit noise, scaled for each SNR.
% Conditions: exact CSI, known guard symbols subtracted, no cyclic prefix.
for seed = [42 137 2024 7919 31415]
    rng(seed,'twister');
    K=16; Nc=8; Lc=16; M=4; A=4; T=100; N=104;
    ks=3:102;
    S=Lc+Nc-1;
    U=cell(K,1);
    params=struct();
    for u=1:K
        U{u}=UplinkUser(M,Nc,Lc,A);
        U{u}.N=N;
    end
    n=T*K;
    rows=(1:S*A).' + repelem((ks-1)*Nc*A,K);
    cols=repmat(1:n,S*A,1);
    out=zeros(3200,8);
    q=0;
    for frame=1:200
        noise=wgn(N*Nc,A,1,'linear','complex');
        params=generateMusaCodebooks(U,frame,params);
        B=zeros(S*A,K);
        X=zeros(K,T);
        alphabet=qammod(0:M-1,M)/sqrt(2);
        for u=1:K
            h=sqrt(1/A/Lc)*wgn(Lc,A,1,'linear','complex');
            U{u}.Channel_Response_k=h;
            g=U{u}.Codebook(:,1)/alphabet(1);
            assert(norm(g*alphabet-U{u}.Codebook,'fro')<1e-12);
            pulses=conv2(h,g);
            B(:,u)=reshape(pulses.',[],1);
            X(u,:)=alphabet(1+U{u}.Sent_Data_k(ks));
        end
        vals=repmat(B,1,T);
        H=sparse(rows(:),cols(:),vals(:),N*Nc*A,n);
        x=X(:);
        G=H'*H;
        d=full(real(diag(G)));
        clean=G*x;
        v=H'*reshape(noise.',[],1);
        if frame==1
            % Check the chip-domain operator against the corrected MATLAB filter.
            for u=1:K
                U{u}.Make_MFilterCoeff();
                U{u}.Noise=noise;
                U{u}.Make_Receiver_Correlated_Noise(Lc,Nc);
                truth=v(u:K:end)*conj(alphabet);
                assert(norm(truth-U{u}.Receiver_Correlated_Noise(ks,:),'fro')<1e-10);
            end
        end
        off=G-spdiags(d,0,n,n);
        power=abs(off).^2;
        for snr=0:2:30
            N0=1/10^(snr/10);
            y=clean+sqrt(N0)*v;
            z=(G+N0*speye(n))\y;
            genie=d.*x+sqrt(N0)*v;
            % Two simultaneous soft cancellation updates after LMMSE.
            % Gaussian residual approximation; estimates are correlated.
            s=z;
            for step=1:2
                if step==1
                    arg=sqrt(2)*s/N0;
                else
                    arg=sqrt(2)*s.*d./variance;
                end
                mu=(tanh(real(arg))+1i*tanh(imag(arg)))/sqrt(2);
                variance=N0*d+power*max(0,1-abs(mu).^2);
                s=y-off*mu;
                if step==1
                    first=s;
                end
            end
            est=[y z first s genie];
            ber=mean((real(est).*real(x)<0)+(imag(est).*imag(x)<0),1)/2;
            q=q+1;
            out(q,:)=[seed snr frame ber];
        end
        if mod(frame,25)==0
            fprintf('Seed %d packet %d/200\n',seed,frame);
        end
    end
    assert(all(isfinite(out(:))));
    writematrix(out,sprintf('control_%d.csv',seed));
end
end
