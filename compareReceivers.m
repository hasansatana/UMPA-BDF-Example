function result = compareReceivers(frames,backend)
% Paired test. Reset both random streams via rng for every mode at each SNR.
if nargin<1, frames=10; end
if nargin<2, backend='auto'; end
modes = {'UMPA','CMFSIC','UMPAwCMFSIC','MMSESIC','UMPAwMMSESIC'};
result = table;
for db = [0 6 10 14]
    for j=1:numel(modes)
        rng(4200+db,'twister');
        [b,g] = simulateMusa(16,8,16,4,4,100,10^(-db/10),frames,modes{j},backend);
        if any(j==[2 4])
            firstB = b;
            firstG = g;
        elseif any(j==[3 5])
            assert(b(1)==firstB && abs(g(1)-firstG)<1e-10);
        end
        row = table(db,modes(j),frames,b(end),g(end)/8,...
            'VariableNames',{'EsN0dB','Receiver','Frames','BER','MetricPerChip'});
        result = [result;row]; %#ok<AGROW>
    end
end
disp(result)
end
