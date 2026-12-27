function [scores,order] = cmfSic(chips,taps,T,rx,a,N0)
% Thesis Eqs. 3.3-3.10, unit symbol energy. Apply the zero-lag model
% to actual CMF samples. Residual ISI and colored CMF noise are unmodeled.
[Nc,K] = size(chips);
[Lc,A,U] = size(taps);
assert(K==U && isequal(size(rx),[T*Nc+Lc-1,A]));
channels = reshape(taps,Lc*A,K);
R = channels'*channels;
Y = zeros(K*Nc,T);
G = zeros(K*Nc,K);
for u=1:K
    q = zeros(Nc*T,1);
    for ant=1:A
        q = q + conv(rx(:,ant),conj(flipud(taps(:,ant,u))),'valid');
    end
    rows = (u-1)*Nc+(1:Nc);
    Y(rows,:) = reshape(q,Nc,T);
    G(rows,:) = chips.*R(u,:);
end
% Flat model across symbols. One ordering and filter per cancellation.
scores = zeros(numel(a),K,T);
order = zeros(K,1);
remaining = 1:K;
for step=1:K
    Z = G(:,remaining);
    W = (Z'*Z+N0*eye(size(Z,2)))\Z';
    gains = real(sum(W.*Z.',2));
    [gain,j] = max(gains);
    u = remaining(j);
    order(step) = u;
    z = W(j,:)*Y;
    s = (2*real(conj(a)*z)-gain*abs(a).^2)/max(1-gain,eps);
    [peak,idx] = max(s,[],1);
    scores(:,u,:) = reshape(s-peak,[],1,T);
    Y = Y-G(:,u)*reshape(a(idx),1,T);
    remaining(j) = [];
end
end
