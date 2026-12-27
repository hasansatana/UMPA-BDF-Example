% Wideband MUSA uplink. See README for receiver modes and data conventions.
% Hasan Aykut Satana and Gokhan Muzaffer Guvensen
ReceiverType = 'UMPA';  % UMPA, MMSESIC, UMPAwMMSESIC, CMFSIC or UMPAwCMFSIC
Backend = 'auto';       % matlab, mex, or auto
OperationMode = 'BERvSNR';
NumberofUsers = 16;
NumberofRealization = 1;
NAntenna = 4;
M = 4;
Nc = 8;
Lc = 16;
N = 100;
saveFigures = true;
if strcmp(OperationMode,'BERvLoading')
    UserVector = 1:2:32;
    SNRList = 30;
else
    assert(strcmp(OperationMode,'BERvSNR'));
    UserVector = NumberofUsers;
    SNRList = 0:2:30;
end
biterrorrateOverloading = zeros(size(UserVector));
GMIOverloading = zeros(size(UserVector));
for LoadingIndex=1:numel(UserVector)
    K = UserVector(LoadingIndex);
    biterrorrateSNR = [];
    biterrorrateMMSESNR = [];
    GMISNR = [];
    for snrIndex=1:numel(SNRList)
        SNRdB = SNRList(snrIndex);
        N0 = 10^(-SNRdB/10);
        [ber,gmi,mmse] = simulateMusa(K,Nc,Lc,NAntenna,M,N,N0,NumberofRealization,ReceiverType,Backend);
        biterrorrateSNR(:,snrIndex) = ber;
        biterrorrateMMSESNR(snrIndex) = mmse;
        GMISNR(:,snrIndex) = gmi/Nc;
        fprintf('K=%d, Es/N0=%g dB, BER=%g, metric/Nc=%g\n',K,SNRdB,ber(end),gmi(end)/Nc);
    end
    biterrorrateOverloading(LoadingIndex) = biterrorrateSNR(end,end);
    GMIOverloading(LoadingIndex) = GMISNR(end,end);
end
Overloading_vector = UserVector/Nc;
if strcmp(OperationMode,'BERvLoading')
    horizontal = Overloading_vector;
    axisLabel = 'Loading K/Nc';
    errors = biterrorrateOverloading;
    rates = GMIOverloading;
    tag = 'OverloadingData';
else
    horizontal = SNRList;
    axisLabel = 'E_s/N_0 (dB)';
    errors = biterrorrateSNR;
    rates = GMISNR;
    tag = 'Data';
end
suffix = sprintf('%dLc%dN_antenna%d',M,Lc,NAntenna);
roundNames = compose('Round %d',1:size(rates,1));
if startsWith(ReceiverType,'UMPAw'), roundNames{1} = 'SIC'; end
rateFig = figure;
plot(horizontal,rates.','LineWidth',1.2); grid on
xlabel(axisLabel); ylabel('s=1 information metric (bits/chip/user)'); title(ReceiverType);
if size(rates,1)>1, legend(roundNames,'Location','southeast'); end
berFig = figure;
semilogy(horizontal,errors.','o-','LineWidth',1.2); grid on
xlabel(axisLabel); ylabel('BER'); title(ReceiverType);
if size(errors,1)>1, legend(roundNames,'Location','southwest'); end
if saveFigures
    if strcmp(OperationMode,'BERvLoading')
        saveas(rateFig,['GMI_Overloading_M' suffix 'fig.fig']);
        saveas(rateFig,['GMI_Overloading_SNR_M' suffix 'tif.tif']);
        saveas(berFig,['FigSNR_M' suffix '.fig']);
        saveas(berFig,['TiffSNR_M' suffix '.tif']);
    else
        saveas(rateFig,['GMI_SNR_M' suffix 'fig.fig']);
        saveas(rateFig,['GMI_SNR_M' suffix 'tif.tif']);
    end
end
outputFile = sprintf('%s%dLc%dN_antenna%d.mat',tag,M,Lc,NAntenna);
save(outputFile,'biterrorrateSNR','biterrorrateMMSESNR','GMISNR','SNRList','ReceiverType',...
    'Backend','UserVector','Overloading_vector','GMIOverloading','biterrorrateOverloading',...
    'OperationMode','M','Nc','Lc','N','NAntenna','NumberofRealization');
