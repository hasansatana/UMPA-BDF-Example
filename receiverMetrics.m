function [ber,rate] = receiverMetrics(decisions,scores,truth)
% Only this evaluation function receives data labels (one-based).
% Thesis Eq. 4.6 at s=1, in bits per user symbol before dividing by Nc.
M = size(scores,1);
I = size(scores,4);
assert(log2(M)==round(log2(M)) && all(isfinite(scores(:))));
assert(isequal(size(truth),[size(scores,2),size(scores,3)]));
assert(all(truth(:)>=1 & truth(:)<=M & truth(:)==floor(truth(:))));
ber = zeros(I,1);
rate = zeros(I,1);
idx = truth(:).'+M*(0:numel(truth)-1);
for it=1:I
    errors = bitxor(uint32(decisions(:,:,it)-1),uint32(truth-1));
    for bit=1:log2(M)
        ber(it) = ber(it)+sum(double(bitget(errors(:),bit)));
    end
    ber(it) = ber(it)/(numel(truth)*log2(M));
    s = reshape(scores(:,:,:,it),M,[]);
    s = s-max(s,[],1);
    % Negative contributions must survive averaging, even at very low SNR.
    rate(it) = log2(M)+mean(s(idx)-log(sum(exp(s),1)))/log(2);
end
end
