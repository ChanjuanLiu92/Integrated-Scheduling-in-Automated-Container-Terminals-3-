function [bestVal,Output,DataSet] = ANLS_BufferLocation_Scode(DataSet,isPlot,OrdExp,NumRun)
% Test a case
% for Exp 3
% YYQ: 20251205
dbstop if error
%% ALNS
if nargin < 3
    NumJob = 40;
    NumQC = 2;    
    NumALV = 5; % unchange 
    NumIter = 600;
    timeMethod = 4;
    isPlot = 1;
    OrdExp = 0;
    
    fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]); 
    DataSet.timeMethod = timeMethod;
    DataSet.NumIter = NumIter;
    DataSet.NumALV = NumALV;
end

%% Main function
[bestVal,Output,DataSet] = ANLS_ASC_AGV_QC_BufferLocation_main(DataSet,isPlot);
Gap = 100*(bestVal-Output.LBound)/Output.LBound;

fprintf('---------> BestObj:%.2f - LowerBd:%.2f - Gap:%.2f%% - RunTime:%.2fs <---------\n',...
    bestVal,Output.LBound,Gap,Output.ProgTime);
fprintf('---------> Adapt-values of multi-method: %s\n',num2str(Output.adaptVal));

%% Save
NumJob = DataSet.NumJob;
NumQC = DataSet.NumQC;
NumALV = DataSet.NumALV; 

if OrdExp > 2
    fileName = sprintf('ALNS_Exp%d_J%d_Q%d_V%d_It%d_TM%d_Result.mat',OrdExp,NumJob,NumQC,NumALV,NumIter,timeMethod);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output');
end

Gap = 100*(bestVal-Output.LBound)/Output.LBound;
fprintf('---------> BestObj:%.2f - LowerBd:%.2f - Gap:%.2f%% - RunTime:%.2fs <---------\n',...
    bestVal,Output.LBound,Gap,Output.ProgTime);
fprintf('---------> Adapt-values of multi-method: %s\n',num2str(Output.adaptVal));
end

function [bestVal,Output,DataSet] = ANLS_ASC_AGV_QC_BufferLocation_main(DataSet,isPlot)
%% ANLS for Section three, Chapter five
% YYQ: 20200817
dbstop if error

%% Read numerical case data
NumJob = DataSet.NumJob;
NumQC = DataSet.NumQC;
NumALV = DataSet.NumALV; 
NumIter = DataSet.NumIter;
timeMethod = DataSet.timeMethod;
fprintf('---------<< RUN: ANLS_ASC_AGV_QC_BufferLocation(%d,%d,%d,%d,%d,%d) >>----------\n',NumJob,NumQC,NumALV,NumIter,timeMethod,isPlot);

%% Lower bound
LBound = LBound_ASC_ALV_QC_BufferLocation(DataSet);
Output.LBound = LBound;

%% Settings fo ALNS algorithm
NumMet = 7;
% timeMethod = 4;
% NumPop = NumMet*3;
% NumIter = 50;
StopIter = 300;
LenCode = NumJob;

Y = rand(1,LenCode); % Initial solution

adaptVal = 60*ones(1,NumMet);
fixVal = 5;
% setMethod = zeros(1,NumPop); % the set of methods for generating a new Pop

%% Initialize outputs of ALNS algorithm
bestVal = inf;
allBestVal = zeros(NumIter,1);
allZ = zeros(NumIter,LenCode);
allBestMet = zeros(NumIter,1);
allMeanVal = zeros(NumIter,1);

tic
%% Main program
for nIt = 1:NumIter
    % Update the value of 'setMethod'
    NumIndMet = round(NumMet*timeMethod*adaptVal./sum(adaptVal));
    NumPop = sum(NumIndMet);
    setMethod = [];
    for nM = 1:NumMet
        setMethod = [setMethod,nM*ones(1,NumIndMet(nM))];
    end
    
    Pop = zeros(NumPop,LenCode);
    outputVal = zeros(NumPop,1);
    
    % Generate a new population based on (Z and methods)
    for nP = 1:NumPop
        GenNMehtod = setMethod(nP);
        Pop(nP,:) = GenN_function(Y,GenNMehtod);
        % Modify the insertion sequence
%         Pop(nP,:) = Modify_InSeq_function(NumALV,NumQC,SeqQCq,Pop(nP,:));
        outputVal(nP,1)= SIA_BufferLocation_Scode(DataSet,Pop(nP,:),0);
        if isPlot == 1
            Gap = 100*(min(outputVal(nP,1),bestVal)-LBound)/LBound;
            fprintf('Iteration: %03d | No.Pop: %02d | No.Method: %d | Result: %.2f | LowerBd: %.2f | Gap: %.2f\n',...
                nIt,nP,GenNMehtod,outputVal(nP,1),LBound,Gap);
        end
    end
    [thisBestV,thisInd] = min(outputVal);
    allMeanVal(nIt,1) = mean(outputVal);
    
    % Ensure the best result and the corresponding insertion sequence
    if thisBestV <= bestVal
        bestVal = thisBestV;
        bestPop = Pop(thisInd,:);
        bestMet = setMethod(thisInd);
        
        allBestVal(nIt) = bestVal;
        allZ(nIt,:) = bestPop;
        allBestMet(nIt) = bestMet;
        
        sameValIter = 1;
    else
        sameValIter = sameValIter+1;
    end
    
    % Adaptive value for all methods
    adaptVal(bestMet) = adaptVal(bestMet)+fixVal; %+(2*rand(1)-1);
    
    % Stopping rule
    if bestVal == LBound || sameValIter >= StopIter
        break
    end
end

%% Return outputs of ALNS algorithm
Output.bestVal = bestVal;
Output.bestPop = bestPop;
Output.allZ = allZ;
Output.allBestMet = allBestMet;
Output.allBestVal = allBestVal;
Output.allMeanVal = allMeanVal;
Output.adaptVal = adaptVal;
Output.ProgTime = toc;
Output.Gap = (bestVal-LBound)/LBound;

%% SIA
[F,bestOutput] = SIA_BufferLocation_Scode(DataSet,bestPop,0);
Output.bestOutput = bestOutput;

%% Plot
if isPlot == 1
    figure
    
    subplot(2,1,1)
    ASC_ALV_Gantt_Plot(DataSet,bestOutput)
    
    subplot(2,1,2)
    best_mean_Plot(DataSet,Output)
end
end

%% The method of generating neighbourhood of best solution of each step
function Z_new = GenN_function(Z,GenNMehtod)
% (Z,NumJob)
LenCode = length(Z);
% NumJob = LenCode/2;
switch GenNMehtod
    case 1
        % Method 1: Inverted sequence method
        Z_new = Z;
        startPos = randi([1,LenCode-1],1,1);
        endPos = randi([startPos+1,LenCode],1,1);
        Z_new(startPos:endPos) = fliplr(Z(startPos:endPos));
        
    case 2
        % Method 2: Swap two-postion method
        Z_new = Z;
        firstPos = randi([1,LenCode-1],1,1);
        secondPos = randi([firstPos+1,LenCode],1,1);
        Z_new([secondPos,firstPos]) = fliplr(Z([firstPos,secondPos]));
        
    case 3
        % Method 3: Swap two-part
        % Z_sw_pa = Z;
        firstPos = randi([1,LenCode-1],1,1);
        secondPos = randi([firstPos+1,LenCode],1,1);
        Z_new = [Z(1:firstPos),Z(firstPos+1:secondPos),Z(secondPos+1:end)];
        
    case 4
        % Method 4: Reinserted job method
        Z_new = Z;
        maxN = randi([1,round(LenCode/2)],1,1);
        for n = 1:maxN
            selJob = Z_new(randi([1,LenCode],1,1));
            insertPos = randi([1,LenCode-1],1,1);
            Z_new(Z_new == selJob) = [];
            Z_new = [Z_new(1:insertPos-1),selJob,Z_new(insertPos:end)];
        end
        
    case 5
        % Method 5: Reinserted part method
        Z_new = Z;
        startPos = randi([1,LenCode-2],1,1);
        endPos = randi([startPos+1,LenCode-1],1,1);
        selPart = Z_new(startPos:endPos);
        Z_new(startPos:endPos) = [];
        insertPos = randi([1,length(Z_new)],1,1);
        Z_new = [Z_new(1:insertPos-1),selPart,Z_new(insertPos:end)];
        
    case 6
        % Method 6: Guass crossover random-seqence method
        randZ = rand(1,LenCode);
        Z_new = Z;
        for n = 1:LenCode
            if rand(1,1) <= 0.2
                Z_new(n) = randZ(n);
            end
        end
        
    case 7
        % Mehtod 7: Random methd
        Z_new = rand(1,LenCode);
end
end

%% Compute LB
function LBound = LBound_ASC_ALV_QC_BufferLocation(DataSet)
% Low-Bound for Section three, Chapter five
% YYQ: 20200828

NumQC = DataSet.NumQC;
NumJob = DataSet.NumJob;
NumASC = DataSet.NumASC;

IsList = DataSet.IsList;
uniASC = DataSet.uniASC;
TS = DataSet.TS;
TV = DataSet.TV;
TQ = DataSet.TQ;
TLoad = DataSet.TLoad;
SeqQCq = DataSet.SeqQCq;

tS = zeros(NumJob,1);
tQ = zeros(NumJob,1);

%% Lowre bound approach
for s = 1:NumASC
    JobByASC = find(IsList == uniASC(s));
    % SortJByS = SeqALV(ismember(SeqALV,JobByASC));
    for q = 1:NumQC
        JobByQC = SeqQCq{q,1};
        SortJByS = JobByQC(ismember(JobByQC,JobByASC)); % The job sequence of each ASC according to the QC-job sequence
        if isempty(SortJByS)
            continue
        end
        tS(SortJByS(1)) = TS(SortJByS(1));
        if length(SortJByS) >= 2
            for i = 2:length(SortJByS)
                tS(SortJByS(i)) = tS(SortJByS(i-1))+TS(SortJByS(i));
            end
        end
    end
end

tVC = tS + TLoad + TV;

for q = 1:NumQC
    JobByQC = SeqQCq{q,1};
    tQ(JobByQC(1)) = tVC(JobByQC(1));
    for j = 2:length(JobByQC)
        tQ(JobByQC(j)) = max(tQ(JobByQC(j-1))+TQ(JobByQC(j-1)),tVC(JobByQC(j)));
    end
end

LBound = max(tQ+TQ);
end

%% Plot: Solutions of best & mean of all iterations
function best_mean_Plot(DataSet,Output)
NumIter = DataSet.NumIter;
bestVal = Output.bestVal;
LowerBd = Output.LBound;
allBestVal = Output.allBestVal;
allMeanVal = Output.allMeanVal;
Gap = Output.Gap;

for nI = 1:NumIter
    thisMVal = allMeanVal(nI);
    % Check if this code stops in advance
    if thisMVal == 0 
        break
    end
    if allBestVal(nI) ~= 0
        thisBVal = allBestVal(nI);
    end
    
    plot(nI,thisBVal,'.b'); hold on
    plot(nI,thisMVal,'.r'); hold on
end
xlabel('Iteration');
ylabel('best/mean value(s)');

title(sprintf('F = %.2f | LB = %.2f | Gap = %.2f',bestVal,LowerBd,100*Gap));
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
F = Output.F;
M = Output.M;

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
title(['ANLS: ',num2str(length(tS)),' Jobs (F = ',num2str(F),' | M = ',num2str(M),')']);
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