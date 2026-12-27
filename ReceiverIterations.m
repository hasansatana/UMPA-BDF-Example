function [decisions, scores] = ReceiverIterations(mf, gram, alphabet, N0, rounds, sic, aided)
%#codegen
% UMPA-BDF for rank-one MUSA. Inputs contain no data labels.
% gram(u,v,d+1) = H(:,u,t)' * H(:,v,t-d) for d >= 0.
% Decisions are one-based alphabet indices. Scores are log metrics.
% Known boundary symbols have already been subtracted from the observation.
K = size(mf,1);
T = size(mf,2);
M = numel(alphabet);
D = size(gram,3)-1;
assert(K>=1 && T>=1 && M>=2 && size(alphabet,2)==1);
assert(size(gram,1)==K && size(gram,2)==K && D>=0);
assert(N0>0 && isfinite(N0) && rounds>=1 && rounds<=100 && rounds==floor(rounds));
assert(size(sic,1)==M && size(sic,2)==K && size(sic,3)==T);
decisions = ones(K,T,rounds);
scores = zeros(M,K,T,rounds);
% 2.11-2.13. Cache real pair metrics with the destination candidate first.
pair = zeros(M,M,K,K,D+1);
phi = zeros(M,K,T);
for u=1:K
    for v=1:K
        for d=0:D
            pair(:,:,u,v,d+1) = (-2/N0)*real((conj(alphabet)*alphabet.')*gram(u,v,d+1));
        end
    end
    for k=1:T
        phi(:,u,k) = (2*real(conj(alphabet)*mf(u,k))-abs(alphabet).^2*real(gram(u,u,1)))/N0;
    end
end
nu = zeros(M,K,K,T);
first = 1;
if aided
    scores(:,:,:,1) = sic;
    for k=1:T
        for u=1:K
            [~,ix] = max(sic(:,u,k));
            decisions(u,k,1) = ix;
        end
    end
    first = 2;
end
for it=first:rounds
    for k=1:T
        history = zeros(M,K,K);
        bias = zeros(M,K);
        for u=1:K
            for v=1:K
                for d=1:min(D,k-1)
                    b = decisions(v,k-d,it);
                    history(:,u,v) = history(:,u,v)+pair(:,b,u,v,d+1);
                end
                if it>1
                    for d=1:min(D,T-k)
                        % 2.18. Transpose the positive-lag table. It includes
                        % the minus sign and noise scaling of the final score.
                        b = decisions(v,k+d,it-1);
                        bias(:,u) = bias(:,u)+pair(b,:,v,u,d+1).';
                    end
                end
            end
        end
        mu = zeros(M,K,K);
        for sweep=1:2
            for pos=1:K
                u = pos;
                if sweep==2
                    u = K+1-pos;
                end
                for j=1:pos-1
                    v = j;
                    if sweep==2
                        v = K+1-j;
                    end
                    % Eq. 2.13 splits the interaction with previous decisions
                    % between the destination and the source of each edge.
                    if aided
                        % Eq. 3.12. Clamp the interferer to the SIC decision.
                        msg = pair(:,decisions(v,k,1),u,v,1);
                    else
                        src = mu(:,v,u)+history(:,v,u);
                        msg = max(pair(:,:,u,v,1)+repmat(src.',M,1),[],2);
                    end
                    msg = msg+history(:,u,v);
                    nu(:,v,u,k) = msg-max(msg);
                end
                % Eqs. 2.14-2.16. Exclude the reverse message exactly once.
                total = phi(:,u,k)+history(:,u,u);
                for v=1:K
                    total = total+nu(:,v,u,k);
                end
                for j=pos+1:K
                    v = j;
                    if sweep==2
                        v = K+1-j;
                    end
                    mu(:,u,v) = total-nu(:,v,u,k);
                end
                if sweep==2
                    posterior = total+bias(:,u);
                    [peak,ix] = max(posterior);
                    decisions(u,k,it) = ix;
                    scores(:,u,k,it) = posterior-peak;
                end
            end
        end
    end
end
end
