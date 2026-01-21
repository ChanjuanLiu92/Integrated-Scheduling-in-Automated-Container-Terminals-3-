function ExpResult = Extended_Paper_ExperiFunc(OrdExp)
%% Numerical experiment for Section three, Chapter five
% YYQ: 20251205
dbstop if error

if nargin < 1
    OrdExp = 3;
end
CF = 0.7;
MF = 0.12;
NumIter = 600;

if OrdExp == 1
    %% Experiment 1 - setting by your hands  
    SIA_BufferLocation_Scode % 20 jobs
    MIP_BufferLocation % 20 jobs
elseif OrdExp == 2
    %% Experiment 2
    % Experiment settings
    NumRun = 6;
    NumJob = 80;
    NumAGV = 4;
    NumQC = 2;
    isPlot =0;
    
    CFList = 0.4:0.1:0.9;
    MFList = 0.06:0.02:0.2;
    IterList = 200:100:1400;
    
    
    % Read data
    fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]);
    DataSet.NumALV = NumAGV;
    DataSet.NumPop = 40;
    
    % Outputs
    bestV = zeros(length(CFList),length(MFList),length(IterList));
    meanV = zeros(length(CFList),length(MFList),length(IterList));
    allV = cell(length(CFList),length(MFList),length(IterList));
    for ic = 4 %1:length(CFList)
        for im = 4 %1:length(MFList)
            for ii = 4:length(IterList)
                DataSet.CF = CFList(ic);
                DataSet.MF = MFList(im);
                DataSet.NumIter = IterList(ii);
                allVal3 = zeros(1,NumRun);
                for ir = 1:NumRun
                    allVal3(ir) = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
                end
                bestV(ic,im,ii) = min(allVal3);
                meanV(ic,im,ii) = mean(allVal3);
                allV{ic,im,ii} = allVal3;
            end
        end
    end
    ExpResult.bestV = bestV;
    ExpResult.meanV = meanV;
    ExpResult.allV = allV;

    %     % Plot 1 - Map-chart for the best values
    %     figure;
    %     [C1,h1]=contourf(bestV,5);
    %     clabel(C1,h1)
    %     colorbar
    %     % Plot 2 - Map-chart for the mean values
    %     figure;
    %     [C2,h2]=contourf(meanV,5);
    %     clabel(C2,h2)
    %     colorbar
    %     % Plot 3 - Box-chart for all values
    %     boxplot(x)
elseif OrdExp == 3
    %% Experiment 3
    % Experiment settings
    NumRun = 6;
    NumAGV = 4;
    NumQC = 2;
    isPlot =0;
    
    JobList = [16:4:60,80:20:400]; % 50:60 (60 error)

    % Outputs
    ftResult = zeros(length(JobList),9); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    allVResult = zeros(length(JobList),NumRun);
    for ij = 1:length(JobList)
        NumJob = JobList(ij);
        fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
        load(['.\CaseData\',fileName]);

        DataSet.NumALV = NumAGV;
        
%         % Method - MIP
%         if NumJob <= 60
%             [F,OutSol] = MIP_BufferLocation(NumJob,NumQC,NumALV,isPlot,OrdExp);
%             ftResult(ij,1) = F;
%             ftResult(ij,2) = OutSol.sol.solvertime;
%         end
        % Method - ALNS
%         DataSet.NumIter = 600;
%         allVal = zeros(1,NumRun);
%         allOut = cell(1,NumRun);
%         for ir = 1:NumRun
%             [bestVal,Output] = ANLS_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
%             allVal(1,ir) = bestVal;
%             allOut{1,ir} = Output;
%         end
%         
%         [minVal,minInd] = min(allVal);
%         ftResult(ij,3) = minVal;
%         ftResult(ij,4) = mean(allVal);
%         
%         minVInd = find(allVal == minVal);
%         minVTime = zeros(size(minVInd));
%         for j = 1:length(minVInd)
%             minVTime(j) = allOut{1,minVInd(j)}.ProgTime;
%         end
%         ftResult(ij,5) = min(minVTime);
%         
% %         ftResult(ij,5) = allOut{1,minInd}.ProgTime;
%         ftResult(ij,6) = allOut{1,minInd}.LBound;
%         allVResult(ij,:) = allVal;
        
        % Method - GA
        DataSet.CF = CF;
        DataSet.MF = MF;
        DataSet.NumPop = 40;
        DataSet.NumIter = NumIter;
        DataSet.NumSIter = 100;
        
        allVal = zeros(1,NumRun);
        allOut = cell(1,NumRun);
        for ir = 1:NumRun
            [bestVal,Output] = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
            allVal(1,ir) = bestVal;
            allOut{1,ir} = Output;
        end
        
        [minVal,minInd] = min(allVal);
        ftResult(ij,7) = minVal;
        minVInd = find(allVal == minVal);
        ftResult(ij,8) = allOut{1,minVInd(1)}.ProgTime;
        ftResult(ij,9) = mean(allVal);
        allVResult(ij,:) = allVal;

    end
    ExpResult.ftResult = ftResult;
    ExpResult.allVResult = allVResult;
    ExpResult.allOut = allOut;
elseif OrdExp == 4
    %% Experiment 4
    % Sensitivity analysis of the AGV number
    NumRun = 10;
    NumQC = 2;
    isPlot =0;
    
    JobList = 80:40:200;
    ALVList = 2:8;
    % Outputs
    ExpResult = zeros(length(JobList),length(ALVList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(ALVList)
            NumJob = JobList(ij);
            NumAGV = ALVList(ia);
            
            fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.CF = CF;
            DataSet.MF = MF;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumAGV;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
elseif OrdExp == 5
    % Sensitivity analysis of the capacity of buffer zone
    %% Experiment 5
    % Experiment settings
    NumRun = 5;
    NumQC = 2;
    isPlot = 0;
    
    NumAGV = 3;
    JobList = 80:40:200;
    BBCapList = 1:6;
    % Outputs
    ExpResult = zeros(length(JobList),length(BBCapList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(BBCapList)
            NumJob = JobList(ij);
            BBCap = BBCapList(ia);
            
            fileName = sprintf('%dJob_%dQC_%dALV_Case5_Data.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.CF = CF;
            DataSet.MF = MF;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumAGV;
            DataSet.BBCap = BBCap;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
    
elseif OrdExp == 6
    % Sensitivity analysis of the AGV speed
     %% Experiment 6
    % Experiment settings
    NumRun = 5;
    NumQC = 2;
    isPlot =0;
    
    NumAGV = 3;
    JobList = 80:40:200;
    AGVSpeedList = [0.5,0.75,1,1.25,1.5];
    % Outputs
    ExpResult = zeros(length(JobList),length(AGVSpeedList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(AGVSpeedList)
            NumJob = JobList(ij);
            SpeedRate = AGVSpeedList(ia);
            fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.CF = CF;
            DataSet.MF = MF;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumAGV;
            DataSet.OrdSpeed = ia;
            DataSet.TLoc = DataSet.TLoc/SpeedRate;
            DataSet.TV = DataSet.TV/SpeedRate;
            DataSet.TALV = DataSet.TALV/SpeedRate;
            DataSet.TB2L = DataSet.TB2L/SpeedRate;
            DataSet.TL2Q = DataSet.TL2Q/SpeedRate;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = GA_BufferLocation_Scode(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
    

end

%% Save results
FileName = sprintf('R1_Exp%d_Results.mat',OrdExp);
save(['.\Result\2-Exp',num2str(OrdExp),'\',FileName],'ExpResult');

end
