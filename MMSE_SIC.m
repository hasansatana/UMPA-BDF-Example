function [scores,order] = MMSE_SIC(H,y,alphabet,N0)
% Ordered block LMMSE-SIC for E|x|^2=1, white chip noise of variance N0.
% H maps time-major symbols (K users per time) to stacked antenna samples.
% H.users gives K and H.matrix is the operator.
K = H.users;
A = H.matrix;
n = size(A,2);
assert(N0>0 && abs(mean(abs(alphabet).^2)-1)<1e-10);
assert(mod(n,K)==0 && iscolumn(y) && size(A,1)==numel(y));
T = n/K;
scores = zeros(numel(alphabet),K,T);
order = zeros(K,T);
% R'*R is the regularized Gram. Reducing the block from the end leaves
% exactly the leading principal system for the next conditional solve.
R = chol(A'*A+N0*speye(n));
rhs = R'\(A'*y);
for t=T:-1:1
    idx = (t-1)*K+(1:K);
    U = full(R(idx,idx));
    G = U'*U;
    b = U'*rhs(idx);
    active = 1:K;
    x = complex(zeros(K,1));
    for step=1:K
        B = G(active,active);
        % Diagonal posterior variance e gives SINR = 1/e-1.
        V = chol(B);
        Q = V\eye(numel(active));
        variance = N0*sum(abs(Q).^2,2);
        [e,j] = min(variance);
        u = active(j);
        order(step,t) = u;
        z = V\(V'\b(active));
        % Gaussian MMSE output likelihood, gain 1-e, variance e*(1-e).
        s = (2*real(conj(alphabet)*z(j))-(1-e)*abs(alphabet).^2)/max(e,eps);
        scores(:,u,t) = s-max(s);
        [~,a] = max(s);
        x(u) = alphabet(a);
        b = b-G(:,u)*x(u);
        active(j) = [];
    end
    earlier = 1:idx(1)-1;
    rhs(earlier) = rhs(earlier)-R(earlier,idx)*x;
end
end
