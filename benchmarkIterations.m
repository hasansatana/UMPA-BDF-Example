function results = benchmarkIterations(backend)
% Reproduce the README sweep. All rounds see the same frames at each SNR.
if nargin == 0, backend = 'mex'; end
assert(ismember(backend,{'matlab','mex'}));
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng));
K = 16;
Nc = 8;
Lc = 16;
rx = 4;
M = 4;
symbols = 100;
frames = 1000;
bits = K * symbols * log2(M) * frames;
snrDb = 0:2:30;
rounds = 6;
rows = zeros(numel(snrDb)*rounds,8);
for k = 1:numel(snrDb)
    db = snrDb(k);
    seed = 4200 + db;
    rng(seed,'twister')
    [b,g] = simulateMusa(K,Nc,Lc,rx,M,symbols,10^(-db/10),frames,'UMPA',backend);
    assert(isequal(size(b),[rounds 1]) && isequal(size(g),size(b)));
    assert(all(isfinite([b;g])) && all(b >= 0 & b <= 1));
    assert(all(g <= log2(M) + 1e-12));
    errors = round(b*bits);
    assert(all(abs(b*bits-errors) < 1e-5));
    for r = 1:rounds
        row = [db seed frames r bits errors(r) errors(r)/bits g(r)/Nc];
        rows((k-1)*rounds+r,:) = row;
        fprintf('UMPA_ROW %d,%d,%d,%d,%d,%d,%.15g,%.15g\n',row);
    end
end
results = array2table(rows,'VariableNames',{'EsN0_dB','Seed','Frames','Round', ...
    'Bits','BitErrors','BER','GMI_s1_bits_per_chip_per_user'});
end
