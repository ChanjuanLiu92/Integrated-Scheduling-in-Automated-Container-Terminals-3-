    function [F,Output] = SIA_BufferLocation_Scode(DataSet,RandKcode,isPlot)
%% SIA for Short-code
% YYQ: 20251205
dbstop if error
if nargin < 2
    NumJob = 10;
    NumQC = 2;
    NumAGV = 4;
    isPlot = 1;
    
    BBCap = 5;
    fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]);
    DataSet.NumALV = NumAGV;
    DataSet.BBCap = BBCap;
    
    LenCode = NumJob;
    RandKcode = rand(1,LenCode); % Initial solution;
%     RandKcode = [0.992973718797584,0.758883245796374,0.338882792638927,0.703037419940068,0.545957270819240,0.955824623776408,0.709648120304390,0.385469870816032,0.462324307195597,0.904262717148084,0.575381293394846,0.415359376814666,0.904090517657065,0.675008265133949,0.306448210155789,0.965820801476370,0.347706297395971,0.558982916696432,0.282679568719993,0.882710684382539,0.264764852281979,0.329078597416538,0.636186021424733,0.909489019272300,0.204771143730448,0.577999085378942,0.563984505525146,0.752180761898240,0.00701536252791168,0.415218379398306,0.779303643820398,0.979382255480411,0.800541944560487,0.689757372786459,0.920699572775824,0.298474719504261,0.185654235883297,0.704327628321932,0.495458388543535,0.0679510626438091,0.555472838685776,0.497561483259128,0.488304723637318,0.699439410964398,0.507382139539113,0.492933163261013,0.926006454282808,0.114280508391705,0.362969826825331,0.287318865023661,0.782533866950370,0.365676888356950,0.811026755858436,0.336173168635266,0.0387902037048034,0.302834396660908,0.565060542040097,0.559159992044108,0.698197281861443,0.769412304947579,0.263678034988642,0.685174380288827,0.0884984047999344,0.219663573485042,0.201041413219622,0.152250378031352,0.180067871418303,0.533394486354860,0.167348129639731,0.189001613255226,0.769987791063659,0.853980627159338,0.184760378208781,0.159861167133072,0.597236175673558,0.669071537530832,0.217549637251253,0.248006799248459,0.493852812830240,0.536482751779236,0.966588157597458,0.729724960824319,0.405545783306518,0.851578486113259,0.713567534148936,0.723748246421446,0.836845436722572,0.0231379476914531,0.600727827969598,0.918123584873936,0.566446196800025,0.788946889973588,0.577350991270974,0.570902220387402,0.429642528594618,0.878409427752844,0.930082870314129,0.0271855944967707,0.382416366848638,0.161236006236840,0.372884173250767,0.573051951383216,0.333143773717798,0.344271442003240,0.178243548199296,0.00122081249907480,0.147958103140396,0.965551532774636,0.458478756012444,0.983167647361926,0.464669272138127,0.766647593404513,0.633466790937736,0.0949377003551862,0.429098879035745,0.637434776066014,0.856187351817741,0.575811261608521,0.860070453342013,0.337636409765976,0.214730837364011,0.940315535060363,0.593744385530660,0.0511742889620849,0.914271498965649,0.686615572425787,0.564060754440123,0.119080892424994,0.850081168621441,0.734488661714357,0.472129625614710,0.455264722208289,0.729217928739772,0.0278420684414210,0.135360094863377,0.253017602214831,0.658904164156806,0.863360266572966,0.0547183387266966,0.950909533788510,0.419573193963447,0.535906095184606,0.293738502779586,0.917349186412374,0.595813119016757,0.300454525166253,0.597344669086186,0.152079246926511,0.894690142329422,0.338567005464027,0.526850284926377,0.567233284685358,0.489620095263431,0.456420603051515,0.836841966814611,0.00677854759773344,0.313715933104737,0.353646652868819,0.158380309072913,0.253783409400234,0.0506192369337133,0.426051602278329,0.260149783720560,0.547321314839623,0.912385095249127,0.109873608228842,0.490003059785849,0.574801794893529,0.426441870220990,0.594644240209697,0.567321608954002,0.432762461584448,0.305878202467754,0.634597718785067,0.495318258269392,0.544472684781199,0.970043065383049,0.0502833447241846,0.530204016292273,0.663124042941413,0.826907277815806,0.883278503809934,0.977412705726943,0.794392337787886,0.711355880232264,0.193609408353542,0.0262997732082828,0.136878808142407,0.369331248098054,0.697142279496519,0.0785586326109101,0.492015856112470,0.516514452805994,0.260790737888753,0.452330198438844,0.639655665833570,0.922797689785101,0.544674775589775,0.717145249614383,0.545218346279882];
    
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

% Job-handoled-by-QC seqeunce
SeqQCq = cell(NumQC,1);
JobByQC = zeros(1,NumQC);
for q = 1:NumQC
    setQJob = find(IqList == q);
    SeqQCq{q,1} = SeqQC(ismember(SeqQC,setQJob));
    JobByQC(q) = SeqQCq{q,1}(1,1);
end

% % Job-handoled-by-ASC seqeunce
% SeqASCs = cell(NumASC,1); % Include row-vectors
% for s = 1:NumASC
%     setSJob = find(IsList == s);
%     SeqASCs{s,1} = SeqALV(ismember(SeqALV,setSJob));
% end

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
while nI <= NumJob
    %% QC operating times
%     if sum(qthQC) <= NumQC
%         % Initial assignment
%         for q = 1:NumQC % NumALV >= NumQC
%             nowJ2AGV(1,q) = JobByQC(1,q);
%         end
%         % Updating 'JobByQC'
%         for q = 1:NumQC
%             if ~isempty(SeqQCq{q,1}(1,qthQC(q)+1))
%                 JobByQC(q) = SeqQCq{q,1}(1,qthQC(q)+1);
%                 qthQC(q) = qthQC(q) + 1;
%             else
%                 JobByQC(q) = 0;
%             end
%         end
%     end
    
    % selecing a first-idle-QC job
    [minQCT,minQCI] = min(lastT2QC);
    selQCjob = JobByQC(minQCI);
    if V2Job(selQCjob) > 0
        minQCI = 3-minQCI;
        selQCjob = JobByQC(minQCI);
    end
    % selecting the first-completing-AGV to transport the job
    [minAGVT,minAGVI] = min(lastT2AGV);
    if nowJ2AGV(minAGVI) == 0
        nowJ2AGV(minAGVI) = selQCjob;
    end
        
    if qthQC(minQCI) < length(SeqQCq{minQCI,1})
        % Updating QC-job-list
        JobByQC(minQCI) = SeqQCq{minQCI,1}(1,qthQC(minQCI)+1);
        qthQC(minQCI) = qthQC(minQCI)+1;
    end
    
    % one time one job, beside initial stage
    for nv = 1:NumAGV  
        if nowJ2AGV(nv) ~= 0
            indJob = nowJ2AGV(nv);
            %% ASC operation simulation
            selASC = IsList(indJob); % Assgined ASC
            indASC = find(uniASC == selASC); % The number of assigned ASC
            BloBuList = BBCap*(indASC-1)+(1:BBCap);
            %> Block buffer
            [minTBuZ,minBuZ] = min(lastT2BuZ(BloBuList));
            %- Saving the results of ASC stage
            tS(indJob) = max([lastT2ASC(indASC)+TS(indJob),minTBuZ(1,1)]); % ASC completion time
%             lastT2BuZ(BloBuList(minBuZ(1,1))) = inf; % ths buffer location is occupied
            SeqASCs{indASC,1} = [SeqASCs{indASC,1},indJob];      
            BZ2Job(indJob) = minBuZ(1,1);
            
            lastT2ASC(indASC) = tS(indJob);

            %% AGV operation simulation
            indAGV = nv;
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
Output.F = F;
Output.M = M;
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