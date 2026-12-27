function [mf,gram,H,y] = musaObservation(chips,taps,T,rx)
% Physical observation after subtracting known guard waveforms.
% chips: Nc x K, taps: Lc x A x K, rx: (T*Nc+Lc-1) x A.
[Nc,K] = size(chips);
[Lc,A,U] = size(taps);
assert(K==U && isequal(size(rx),[T*Nc+Lc-1,A]));
S = Nc+Lc-1;
L = ceil(S/Nc);
B = complex(zeros(S*A,K));
for u=1:K
    pulse = conv2(taps(:,:,u),chips(:,u));
    B(:,u) = reshape(pulse.',[],1);
end
% Only the positive lags are stored. No cyclic extension.
gram = complex(zeros(K,K,L));
for d=0:L-1
    shift = d*Nc*A;
    gram(:,:,d+1) = B(1:end-shift,:)'*B(1+shift:end,:);
end
y = reshape(rx.',[],1);
mf = complex(zeros(K,T));
for t=1:T
    mf(:,t) = B'*y((t-1)*Nc*A+(1:S*A));
end
if nargout>2
    rows = (1:S*A).' + repelem((0:T-1)*Nc*A,K);
    cols = repmat(1:K*T,S*A,1);
    values = repmat(B,1,T);
    H.matrix = sparse(rows(:),cols(:),values(:),numel(y),K*T);
    H.users = K;
end
end
