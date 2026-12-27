function testReceiver(checkMex)
% Run from the repository root. No test creates figures or overwrites results.
if nargin==0, checkMex = exist('umpaCore_mex','file')==3; end
rng(42,'twister');
nc = @(m,n) (randn(m,n)+1i*randn(m,n))/sqrt(2);
worst = 0;
for cfg = [1 1 1 1 4 1; 2 4 1 2 4 11; 3 4 9 2 16 9; 16 8 16 4 4 100].'
    K = cfg(1); C = cfg(2); Lc = cfg(3); A = cfg(4); M = cfg(5); T = cfg(6);
    a = qammod((0:M-1).',M,'UnitAveragePower',true);
    h = reshape(nc(Lc,A*K),Lc,A,K)/sqrt(A*Lc);
    g = nc(C,K)/sqrt(C);
    truth = randi(M,K,T);
    clean = zeros(C*T+Lc-1,A);
    for u=1:K
        tx = reshape(g(:,u)*reshape(a(truth(u,:)),1,[]),[],1);
        clean = clean+conv2(tx,h(:,:,u));
    end
    N0 = 0.13;
    rx = clean+sqrt(N0)*nc(size(clean,1),A);
    [mf,G,H,y] = musaObservation(g,h,T,rx);
    B = H.matrix;
    assert(norm(B*a(truth(:))-reshape(clean.',[],1))<1e-10);
    assert(norm(B'*y-mf(:))<1e-10);
    for d=0:min(T-1,size(G,3)-1)
        assert(norm(full(B(:,d*K+(1:K))'*B(:,1:K))-G(:,:,d+1),'fro')<1e-10);
    end
    [sic,order] = MMSE_SIC(H,y,a,N0);
    assert(isequal(sort(order),repmat((1:K)',1,T)));
    if K<=3
        % Independent chip-domain LMMSE solves after each cancellation.
        active = 1:K*T;
        residual = y;
        for t=T:-1:1
            for j=1:K
                Z = B(:,active);
                W = full(Z)'/(full(Z*Z')+N0*eye(numel(y)));
                z = W*residual;
                gain = real(diag(W*Z));
                eligible = find(active>(t-1)*K);
                [~,best] = max(gain(eligible));
                p = eligible(best);
                u = active(p)-(t-1)*K;
                assert(order(j,t)==u);
                s = (2*real(conj(a)*z(p))-gain(p)*abs(a).^2)/(1-gain(p));
                assert(max(abs(s-max(s)-sic(:,u,t)))<1e-8);
                [~,b] = max(s);
                residual = residual-Z(:,p)*a(b);
                active(p) = [];
            end
        end
    end
    for aided=[false,true]
        args = {complex(mf),complex(G),complex(a),N0,6,sic,aided};
        [dec,s] = ReceiverIterations(args{:});
        [ber,gmi] = receiverMetrics(dec,s,truth);
        assert(all(isfinite(gmi)) && all(gmi<=log2(M)+1e-10));
        if aided
            assert(isequal(s(:,:,:,1),sic));
            if K<=3
                % Direct Euclidean slice with past from this round and
                % future from the previous round. Clamp same-time peers.
                for t=1:T
                    x = dec(:,:,1);
                    x(:,1:t-1) = dec(:,1:t-1,2);
                    for u=1:K
                        hcol = B(:,(t-1)*K+u);
                        res = y-B*a(x(:))+hcol*a(x(u,t));
                        cost = -sum(abs(res-hcol*a.').^2,1).'/N0;
                        assert(max(abs(s(:,u,t,2)-(cost-max(cost))))<1e-8);
                    end
                end
            end
        elseif K==2 && Lc==1
            % A tree of two users has exact max-log marginal scores.
            for t=1:T
                cost = zeros(M);
                for i=1:M
                    for j=1:M
                        cost(i,j) = -norm(rx((t-1)*C+(1:C),:).'-reshape(B((t-1)*C*A+(1:C*A),(t-1)*K+(1:K))*[a(i);a(j)],A,C),'fro')^2/N0;
                    end
                end
                ref = [max(cost,[],2),max(cost,[],1).'];
                assert(max(abs(s(:,:,t,1)-(ref-max(ref,[],1))),[],'all')<1e-9);
            end
        end
        if checkMex
            [dm,sm] = umpaCore_mex(args{:});
            [bm,gm] = receiverMetrics(dm,sm,truth);
            gap = max(abs(s(:)-sm(:)));
            worst = max(worst,gap);
            assert(isequal(dm,dec) && isequal(bm,ber) && gap<1e-8 && max(abs(gmi-gm))<1e-9);
        end
    end
    fprintf('Passed K=%d Nc=%d Lc=%d A=%d M=%d T=%d\n',cfg);
end
% Negative information must not be clipped, even when posterior odds overflow.
[err,r] = receiverMetrics(2,[-1000;0],1);
assert(err==1 && isfinite(r) && r<-1000);
[~,r] = receiverMetrics(1,[0;0],1);
assert(r==0);
% Guard against a missing future term. First pass uses past only.
s0 = zeros(2,1,2);
[~,s] = ReceiverIterations([.1 2],reshape([1 .4],1,1,2),[-1;1],1,2,s0,false);
assert(s(2,1,1,1)>s(1,1,1,1) && s(1,1,1,2)>s(2,1,1,2));
% Independent white-noise case with orthogonal CMFs. The two SIC
% implementations must agree, including after a cancellation.
taps = reshape(eye(2),1,2,2);
chips = [1 0;0 .7];
a = qammod((0:3).',4,'UnitAveragePower',true);
rx = nc(12,2);
[~,~,H,y] = musaObservation(chips,taps,6,rx);
[sic,ord] = MMSE_SIC(H,y,a,.32);
[cs,co] = cmfSic(chips,taps,6,rx,a,.32);
assert(max(abs(sic(:)-cs(:)))<1e-9 && isequal(ord,repmat(co,1,6)));
% QPSK at Es/N0=0 dB. BER=Q(1), MI about 0.9719 bits/symbol.
T = 20000;
truth = randi(4,1,T);
mf = reshape(a(truth),1,T)+nc(1,T);
args = {mf,1,a,1,1,zeros(4,1,T),false};
[dec,s] = ReceiverIterations(args{:});
[b,r] = receiverMetrics(dec,s,truth);
assert(abs(b-.158655)<.01 && abs(r-.97189)<.04);
fprintf('QPSK 0 dB BER %.6f metric %.6f bits/symbol\n',b,r);
if checkMex
    [dm,sm] = umpaCore_mex(args{:});
    assert(isequal(dm,dec) && max(abs(sm(:)-s(:)))<1e-9);
end
for mode={'UMPA','MMSESIC','UMPAwMMSESIC','CMFSIC','UMPAwCMFSIC'}
    rng(137);
    [b,g,m] = simulateMusa(4,4,6,2,4,10,.2,2,mode{1},'matlab');
    if checkMex
        rng(137);
        [bm,gm,mm] = simulateMusa(4,4,6,2,4,10,.2,2,mode{1},'mex');
        assert(isequal(b,bm) && isequaln(m,mm) && norm(g-gm)<1e-9);
    end
    fprintf('%s BER %.8g, score %.8g bits/symbol\n',mode{1},b(end),g(end));
end
fprintf('All tests passed. MEX enabled %d, max score difference %.3g\n',checkMex,worst);
end
