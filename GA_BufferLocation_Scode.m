function [bestVal,Output,DataSet] = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,NumRun)
% for Exps
% YYQ: 20251205
dbstop if error
%% GA
if nargin < 4
    NumJob = 80;
    NumQC = 2;
    NumAGV = 4;
    isPlot = 1;
    OrdExp = 0;
    
    fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]);
    DataSet.CF = 0.8;
    DataSet.MF = 0.1;
    DataSet.NumPop = 40;
    DataSet.NumIter = 400;
    DataSet.NumSIter = 100;
    
    DataSet.NumALV = NumAGV;
    DataSet.BBCap = 5;
    
    SpeedRate = 0.5;
    DataSet.TLoc = DataSet.TLoc/SpeedRate;
    DataSet.TV = DataSet.TV/SpeedRate;
    DataSet.TALV = DataSet.TALV/SpeedRate;
    DataSet.TB2L = DataSet.TB2L/SpeedRate;
    DataSet.TL2Q = DataSet.TL2Q/SpeedRate;
end
NumJob= DataSet.NumJob;
NumAGV= DataSet.NumALV;

% Read the data set
DataSet.I = NumJob;
DataSet.LB = zeros(1,2*NumJob);
DataSet.UB = ones(1,2*NumJob);

tic
[bestVal,Output,DataSet] = GA_Multi_Buffers_main(DataSet,isPlot);
Output.ProgTime = toc;

%% Save
if OrdExp == 2
    NumCF = DataSet.CF*100;
    NumMF = DataSet.MF*100;
    NumIter = DataSet.NumIter;
    fileName = sprintf('GA_Exp%d_J%d_CF%d_MF%d_NR%d_NI%d_Result.mat',OrdExp,NumJob,NumCF,NumMF,NumIter,NumRun);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output','DataSet');
elseif OrdExp == 3
    fileName = sprintf('GA_Exp%d_J%d_NR%d_Result.mat',OrdExp,NumJob,NumRun);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output','DataSet');
elseif OrdExp == 4
    fileName = sprintf('GA_Exp%d_J%d_V%d_Run%d_Result.mat',OrdExp,NumJob,NumAGV,NumRun);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output','DataSet');
elseif OrdExp == 5
    fileName = sprintf('GA_Exp%d_J%d_BB%d_Run%d_Result.mat',OrdExp,NumJob,DataSet.BBCap,NumRun);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output','DataSet');
elseif OrdExp == 6
    fileName = sprintf('GA_Exp%d_J%d_Speed%d_Run%d_Result.mat',OrdExp,NumJob,DataSet.OrdSpeed,NumRun);
    save(['.\Result\2-Exp',num2str(OrdExp),'\',fileName],'bestVal','Output','DataSet');
end


fprintf('---------> BestObj:%.2f - RunTime:%.2fs <---------\n',bestVal,Output.ProgTime);
end

%% GA主函数
function [fval,Output,DataSet] = GA_Multi_Buffers_main(DataSet,isPlot)
% The gene length
I = DataSet.I;
% The gene ranges
LB = DataSet.LB;
UB = DataSet.UB;
% Algorithm settings
CF = DataSet.CF;
MF = DataSet.MF;
NumPop = DataSet.NumPop;
NumIter = DataSet.NumIter;
NumSIter = 200; % DataSet.NumSIter;

% Ensure the initial population size
pop = zeros(NumPop,I);
% A heuristic to generate a chromosome
% pop(end,:) = generatInitialChromo(NT_DATA); % 生成初始解function

% Creating the remaining chromosomes in the initial population
for i = 1:NumPop 
    pop(i,:) = rand(1,I);
end

% Custom functions
FitnessFcn = @(x) ga_fitness(x,DataSet);  %适应度函数（x为变量，其他为参数）
% my_plot = @(options,state,flag) ga_plot(options,state,flag,I,NT_DATA); %自定义画图函数

%GA函数属性
options = gaoptimset('PopulationType','doubleVector',... % 编码方式
    'PopulationSize',NumPop, ... % 种群大小
    'Vectorized','on',... % 适应度函数 向量化
    'TimeLimit',inf,... % 运行时间限制
    'StallGenLimit',NumSIter,... % 'StallGenLimit',Inf；经历n代最优值无变化时停止迭代
    'TolFun',0,... % 使得'StallGenLimit'有效
    'Generations',NumIter); % 迭代次数限制   

if isPlot == 1
options = gaoptimset(options,... % 画图函数 my_plot
    'PlotFcn', {@gaplotbestf,@gaplotbestindiv,@gaplotdistance,@gaplotexpectation}); 
end

options = gaoptimset(options,... % 
    'CreationFcn',@ga_creation,...
    'InitialPopulation',pop); % 初始种群确定

options = gaoptimset(options,...
    'selectionFcn',@selectionroulette,...
    'CrossoverFcn',@crossoverscattered,... % 交叉函数 eval(NT_DATA.cross_opt) @crossoverscattered @crossovertwopoint @crossoversinglepoint
    'CrossoverFraction',CF,... % 交叉概率
    'EliteCount','0.05*PopulationSize',...% 精英个体数目
    'MutationFcn',{@mutationuniform,MF}); % 变异函数及变异概率 eval(NT_DATA.mutat_opt) {@mutationuniform,MF}  {@mutationgaussian,scale,shrink}

[x,fval,reason,output] = ga(FitnessFcn,I,[],[],[],[],LB,UB,[],options);

%% SIA
LBound = LBound_ASC_ALV_QC_BufferLocation(DataSet);
Output.LBound = LBound;

[bestVal,bestOutput] = SIA_BufferLocation_Scode(DataSet,x,0);

Output.bestVal = bestVal;
Output.bestPop = x;
Output.bestOutput = bestOutput;
Output.reason = reason;
Output.output = output;
Output.allZ = pop;
Output.Gap = (bestVal-LBound)/LBound;
%% Plot
if isPlot == 1
    figure; ASC_ALV_Gantt_Plot(DataSet,bestOutput)   
end
end

%% 初始种群生成 - Main-function
function Population = ga_creation(GenomeLength,FitnessFcn,options)
I = GenomeLength;  % GenomeLength 基因长度
totalPopulation = sum(options.PopulationSize);  %种群数目
initPopProvided = size(options.InitialPopulation,1);  %被提供的种群数目
individualsToCreate = totalPopulation - initPopProvided;
% 初始化种群矩阵
Population = zeros(totalPopulation,GenomeLength);
Population(1:initPopProvided,:) = options.InitialPopulation;
for i = 1:individualsToCreate 
    Population(initPopProvided+i,:)  = rand(1,I);
end
end

%% 适应度函数 - Main-function
function makespans = ga_fitness(thisPops,DataSet)
dbstop if error
makespans = zeros(size(thisPops,1),1); % 种群的作业完成时间
% 解码过程
for pj = 1:size(thisPops,1)
    Pop = thisPops(pj,:);
    f = SIA_BufferLocation_Scode(DataSet,Pop,0);
  
    % 每个个体的作业时间
    makespans(pj) = f;
end
% fprintf('求适应度函数值得种群数目 %f \n',length(makespans)); %变异个体数目--------------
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
title(['GA: ',num2str(length(tS)),' Jobs (F = ',num2str(F),' | M = ',num2str(M),')']);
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