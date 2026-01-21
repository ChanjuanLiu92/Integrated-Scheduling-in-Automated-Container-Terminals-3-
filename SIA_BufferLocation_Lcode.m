function [F,Output] = SIA_BufferLocation_Lcode(DataSet,RandKcode,isPlot)
%% SIA for Long-code
% YYQ: 20251205
dbstop if error
if nargin < 2
    NumJob = 80;
    NumQC = 2;
    NumAGV = 4;
    isPlot = 1;
    
    fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]);
    DataSet.NumALV = NumAGV;
    
    LenCode = NumJob*2;
    RandKcode = rand(1,LenCode); % Initial solution;
    
end

%% Read dataset
NumJob = DataSet.NumJob;
NumASC = DataSet.NumASC;
NumAGV = DataSet.NumALV;
NumQC = DataSet.NumQC;
NumLoc = DataSet.NumLoc;
BBCap = DataSet.BBCap;
% ABCap = DataSet.ABCap;
IqList = DataSet.IqList;
IsList = DataSet.IsList;
TS = DataSet.TS;
TV = DataSet.TV;
TLoc = DataSet.TLoc;
TALV = DataSet.TALV;
TQ = DataSet.TQ;
TB2L = DataSet.TB2L;
TL2Q = DataSet.TL2Q;
TLoad = DataSet.TLoad;
uniASC = DataSet.uniASC;
LocQCq = DataSet.LocQCq;

%% Insertion sequence
[~, SeqQC] = sort(RandKcode(1:NumJob));
[~, SeqAGV] = sort(RandKcode(NumJob+1:end));

% Job-handoled-by-QC seqeunce
SeqQCq = cell(NumQC,1);
JobByQC = zeros(1,NumQC);
for q = 1:NumQC
    setQJob = find(IqList == q);
    SeqQCq{q,1} = SeqQC(ismember(SeqQC,setQJob));
    JobByQC(q) = SeqQCq{q,1}(1,1);
end

% Job-handoled-by-ASC seqeunce
SeqASCs = cell(NumASC,1); % Include row-vectors
for s = 1:NumASC
    setSJob = find(IsList == s);
    SeqASCs{s,1} = SeqAGV(ismember(SeqAGV,setSJob));
end

%% Initialize the internal parameters
lastT2ASC = zeros(1,NumASC); % The ASC starting time of last job

lastT2BuZ = zeros(1,NumASC*BBCap);

lastT2AGV = zeros(1,NumAGV); % The ALV completing time of last job
lastJ2AGV = zeros(1,NumAGV);  % The last job transported by ALV
nowJ2AGV = lastT2AGV;

lastT2BuL = zeros(1,NumLoc); % Assume that the operating positon of QCs are fix
% lastJ2BuL = zeros(1,NumLoc);

lastT2QC = zeros(1,NumQC);
qthQC = ones(1,NumQC);

%% Initialize the outputs
tS = zeros(NumJob,1); 
SeqASCs = cell(NumASC,1);

BZ2Job = zeros(NumJob,1); 

tV = zeros(NumJob,1); 
SeqAGVv = cell(NumAGV,1);
V2Job = zeros(NumJob,1);

L2Job = zeros(NumJob,1);
enL2Job = zeros(NumJob,1);
tI = zeros(NumJob,1);
tO = zeros(NumJob,1);

tQ = zeros(NumJob,1);
tW = zeros(NumJob,1);


%% Simulation process
nI = 1;
% QCjobS = 1;
QCjobE = 0;
sortJ2AGV = [];
while nI <= NumJob
    %%  sub-AGV-jobs from QC-job sequence
    if isempty(sortJ2AGV)
        QCjobS = QCjobE+1;
        QCjobE = QCjobS+NumAGV-1;
        listJ2AGV = SeqQC(QCjobS:min(QCjobE,NumJob));
        sortJ2AGV = SeqAGV(ismember(SeqAGV,listJ2AGV));
    end
    
    % selecing a QC job
    selQCjob = sortJ2AGV(1);
    minQCI = IqList(selQCjob);

    % selecting the first-completing-AGV to transport the job
    [minAGVT,minAGVI] = min(lastT2AGV);
    if nowJ2AGV(minAGVI) == 0
        nowJ2AGV(minAGVI) = selQCjob;
        sortJ2AGV(1) = [];
    end
        
    % one time one job, beside initial stage
    for i = 1:NumAGV  
        if nowJ2AGV(i) ~= 0
            indJob = nowJ2AGV(i);
            %% ASC operation simulation
            selASC = IsList(indJob); % Assgined ASC
            indASC = find(uniASC == selASC); % The number of assigned ASC
            BloBuList = BBCap*(indASC-1)+(1:BBCap);
            %> Block buffer
            [minTBuZ,minBuZ] = min(lastT2BuZ(BloBuList));
            %- Saving the results of ASC stage
            tS(indJob) = max([lastT2ASC(indASC)+TS(indJob),minTBuZ(1,1)]); % ASC completion time
            % lastT2BuZ(BloBuList(minBuZ(1,1))) = inf; % ths buffer location is occupied
            SeqASCs{indASC,1} = [SeqASCs{indASC,1},indJob];      
            BZ2Job(indJob) = minBuZ(1,1);
            
            lastT2ASC(indASC) = tS(indJob);

            %% AGV operation simulation
            indAGV = i;
            preVJob = lastJ2AGV(indAGV);
            if preVJob == 0
                lastT2AGV(indAGV) = 0;
            else
                lastT2AGV(indAGV) = tQ(preVJob)+TALV(preVJob,indJob); % tV(preVJob)+TV(preVJob)
            end
            
            %- Saving the results of AGV stage
            tV(indJob) = max(tS(indJob),lastT2AGV(indAGV))+TLoad; % AGV start time
            SeqAGVv{indAGV,1} = [SeqAGVv{indAGV,1},indJob];      
            V2Job(indJob) = indAGV;
            
            lastJ2AGV(indAGV) = indJob;
            lastT2BuZ(BloBuList(minBuZ(1,1))) = tV(indJob);
 
            %% + QC operation simulation
            indQC = IqList(indJob); 
            [maxTQ,isEnL] = max([tV(indJob)+TV(indJob),lastT2QC(indQC)]);
            enL2Job(indJob) = isEnL-1;

            tQ(indJob) = maxTQ; % QC start time
            %> Block lane
            if isEnL == 2
                %- AGV waiting QC
                TBuLlist = zeros(length(LocQCq),2); % [tI,tQ]
                for nl = 1:length(LocQCq)
                    TBuLlist(nl,1) = max(tV(indJob)+TB2L(indJob,nl),lastT2BuL(nl));
                    TBuLlist(nl,2) = TBuLlist(nl,1)+TLoc+TL2Q(nl,indJob);
                end
                possiBuL = find(TBuLlist(:,2)<=tQ(indJob));
                if ~isempty(possiBuL)
                    [minTBuL,minBuL] = min(TBuLlist(possiBuL,1));
                    L2Job(indJob) = possiBuL(minBuL(1,1));
                    tI(indJob) = minTBuL;
                    tO(indJob) = tQ(indJob)-TL2Q(L2Job(indJob),indJob);
                    lastT2BuL(L2Job(indJob)) = tO(indJob);
                else
                    enL2Job(indJob) = 0;
                end
            else
                %- QC waiting AGV
                tW(indJob) = tV(indJob)+TV(indJob)-lastT2QC(indQC);
            end
            
            nowJ2AGV(indAGV) = 0;
            lastT2AGV(indAGV) = maxTQ;
            lastT2QC(indQC) = tQ(indJob)+TQ(indJob);         
        end
        
    end
    nI = nI + 1;
end

F = sum(tW);
M = max(tQ+TQ);
Output.M = M;
Output.F = F;
Output.tS = tS;
Output.tV = tV;
Output.tI = tI;
Output.tO = tO;
Output.tQ = tQ;
Output.tW = tW;
Output.V2Job = V2Job;
Output.L2Job = L2Job;
Output.enL2Job = enL2Job;
if isPlot == 1
    figure; ASC_ALV_Gantt_Plot(DataSet,Output)
end
end

%% Plot: ASC & ALV & QC operating process - Gantt chart
function ASC_ALV_Gantt_Plot(DataSet,Output)
% YYQ: 2020-0812
% NumJob = DataSet.NumJob;
NumQC = DataSet.NumQC;
NumALV = DataSet.NumALV;
NumASC = DataSet.NumASC;
IqList = DataSet.IqList;
IsList = DataSet.IsList;
TS = DataSet.TS;
TV = DataSet.TV;
TB2L = DataSet.TB2L;
TL2Q = DataSet.TL2Q;
TLoc = DataSet.TLoc;
TALV = DataSet.TALV;
TQ = DataSet.TQ;

tS = Output.tS;
tV = Output.tV;
tI = Output.tI;
tO = Output.tO;
tQ = Output.tQ;
V2Job = Output.V2Job;
L2Job =Output.L2Job;
enL2Job = Output.enL2Job;
M = Output.M;
F = Output.F;

%% ASC stage
uniASC = sort(unique(IsList));
for s = 1:NumASC
    ns = uniASC(s);
    Is = find(IsList == ns);
    for iJob = Is
        x1 = tS(iJob)-TS(iJob);
        y1 = s-0.2;
        w1 = TS(iJob);
        h1 = 0.4;
        rectangle('Position',[x1,y1,w1,h1],'EdgeColor', 'r');
        text(x1+10,y1+0.2,num2str(iJob));
    end
    hold on
end

%% ALV stage
for v = 1:NumALV
    Iv = find(V2Job' == v);
    IvT = sortrows([Iv',tV(Iv)],2);
    Iv = IvT(:,1)';
    for i = 1:length(Iv)
        iJob = Iv(i);
        x2 = tV(iJob);
        y2 = NumASC+1+v-0.2;
        h2 = 0.4;
        if enL2Job(iJob) == 0
            if L2Job(iJob) == 0
                w2 = TV(iJob);
            else
                w2 = TB2L(iJob,L2Job(iJob))+TLoc+TL2Q(L2Job(iJob),iJob);
            end
            rectangle('Position',[x2,y2,w2,h2],'EdgeColor', 'b'); hold on
            text(x2,y2+0.2,num2str(iJob));
        else
            w21 = tI(iJob)-x2;
            rectangle('Position',[x2,y2,w21,h2],'EdgeColor', 'b'); hold on
            text(x2,y2+0.2,num2str(iJob));
            
            x22 = tI(iJob);
            w22 = tO(iJob)-x22;
            rectangle('Position',[x22,y2,w22,h2],'EdgeColor', 'g'); hold on
            text(x22+w22/2,y2+0.2,['L',num2str(L2Job(iJob))]);
            
            x23 = tO(iJob);
            w23 = tQ(iJob)-x23;
            rectangle('Position',[x23,y2,w23,h2],'EdgeColor', 'b'); hold on
        end
        if i >=2
            x24 = tQ(Iv(i-1));
            w24 = TALV(Iv(i-1),iJob);
            rectangle('Position',[x24,y2,w24,h2],'EdgeColor', 'k'); hold on
        end
    end
    
end

%% QC stage
for q = 1:NumQC
    Iq = find(IqList == q);
    for iJob = Iq
        x3 = tQ(iJob);
        y3 =  NumASC+1+NumALV+1+q-0.2;
        w3 = TQ(iJob);
        h3 = 0.4;
        rectangle('Position',[x3,y3,w3,h3],'EdgeColor', 'r');
        text(x3+10,y3+0.2,num2str(iJob));
    end
    hold on
end

%% Settings fo figure
title([num2str(length(tS)),' Jobs (F = ',num2str(F),' | M = ',num2str(M),')']);
axis on;  
set(gca,'ytick',1:NumASC+NumALV+NumQC+3); 
Yticklabel = cell(NumASC+NumALV+NumQC+3);
for yl = 1:NumASC+NumALV+NumQC+3
    if yl <= NumASC
        Yticklabel{yl} = ['S',num2str(uniASC(yl))];
    elseif yl == NumASC+1
        Yticklabel{yl} = [];
    elseif yl > NumASC+1 && yl <= NumASC+NumALV+1
        Yticklabel{yl} = ['V',num2str(yl-NumASC-1)];
    elseif yl == NumASC+NumALV+2
        Yticklabel{yl} = [];
    elseif yl > NumASC+NumALV+2 && yl <= NumASC+NumALV+NumQC+2
        Yticklabel{yl} = ['Q',num2str(yl-NumASC-NumALV-2)];
    else
        Yticklabel{yl} = [];
    end
end
set(gca,'yticklabel',Yticklabel);
xlabel('Time(s)')
ylabel('Equipment');
axis([0,inf,0,NumASC+NumALV+NumQC+3])
hold off
end