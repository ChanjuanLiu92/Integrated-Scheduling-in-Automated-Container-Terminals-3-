%% Numerical case data for Section three, Chapter five
% Date: 20200818
% Author: YYQ
dbstop if error

load('OriginDataset.mat')
% mOrigData
% No.,Block,Bay,Row,Tier,CoorX(m),CoorY(m),CoorZ(m),E/F,Weight(ton),ASC_time(s),QC_time(s),QC_assigned

JobCSize = [10:1:89,90:10:400];
QCCSize = 2*ones(size(JobCSize));
ALVCSize = QCCSize*2;
for ic = 1:length(JobCSize)
    %% Read dataset
    NumJob = JobCSize(ic);
    NumQC = QCCSize(ic);
    NumALV = ALVCSize(ic);
    
    NumLoc = 40;
    LenLoc = 14;
    ALVspeed = 6;
    % Buffers' capacities
    % BBCap = 5;
    % NumRoad = 22;
    
    % Selectthe jobs, bmax:15280, b10:7230
    setJob = randi([1,7230],NumJob,1);
    
    % Ensure NumASC, Iq and Is based on Input-Data
    IqList = round((NumQC-1)*mOrigData(setJob,13))'+1;
    IsList = mOrigData(setJob,2)';
    uniASC = unique(IsList);
    NumASC = length(uniASC);
    
    % Parameters fo opt-time
    TS = mOrigData(setJob,11);
    TQ = mOrigData(setJob,12);
    TLoad = 20;
    TLoc = LenLoc/ALVspeed;
    TV = zeros(NumJob,1);
    TALV = zeros(NumJob,NumJob);
    TB2L = zeros(NumJob,NumLoc);
    TL2Q = zeros(NumLoc,NumJob);
    for i = 1:NumJob
        TV(i) = mTimeB2Q(IsList(i),IqList(i));
        for j = 1:NumJob
            TALV(i,j) = mTimeQ2B(IqList(i),IsList(j));
        end
        
        ib = IsList(i);
        iq = IqList(i);
        for l = 1:NumLoc
            TB2L(i,l) = mTimeB2L(ib,l);
            if mLoc2Q(l,iq) == 1
                TL2Q(l,i) = mTimeL2Q(l,iq);
            end
        end
    end
    
    % Job-handled-by-QC sequence
    SeqQCq = cell(NumQC,1);
    LocQCq = cell(NumQC,1);
    SeqJobQC = mOrigData(setJob,14);
    for iq = 1:NumQC
        setQJob = find(IqList == iq);
        sortJobs = sortrows([setQJob',SeqJobQC(setQJob')],2);
        SeqQCq{iq,1} = sortJobs(:,1)';
        LocQCq{iq,1} = find(mLoc2Q(:,iq)' > 0);
    end
    
    DataSet.NumJob = NumJob;
    DataSet.NumASC = NumASC;
    DataSet.NumALV = NumALV;
    DataSet.NumQC = NumQC;
    DataSet.NumLoc = NumLoc;
    DataSet.BBCap = BBCap;
    DataSet.ABCap = ABCap;
    DataSet.IqList = IqList;
    DataSet.IsList = IsList;
    DataSet.TS = TS;
    DataSet.TV = TV;
    DataSet.TLoc = TLoc;
    DataSet.TALV = TALV;
    DataSet.TQ = TQ;
    DataSet.TB2L = TB2L;
    DataSet.TL2Q = TL2Q;
    DataSet.TLoad = TLoad;
    DataSet.uniASC = uniASC;
    DataSet.SeqQCq = SeqQCq;
    DataSet.LocQCq = LocQCq;
    % DataSet.NumIter = NumIter;
    
    %% Save case data
    fileName = [num2str(NumJob),'Job_',num2str(NumQC),'QC_',num2str(NumALV),'ALV_CaseData'];
    save(['.\CaseData\',fileName,'.mat'],'DataSet');
%     save(['.\CaseData\',fileName,'.mat'],'-struct','DataSet');
end