function [bestfit, ResultsArray, NFEval] = L_SRTDE(NVars, func_num, MaxFEval, fopt)
% L_SRTDE  MATLAB implementation after L-SRTDE, success rate-based adaptive differential
% evolution with linear population size reduction.
%
%   NVars      problem dimension
%   func_num   index handed on to the objective, cec17_test_func(x, NVars, func_num)
%   MaxFEval   evaluation budget
%   fopt       known optimum, subtracted from the values of the convergence record
%   bestfit    best objective value found
%   ResultsArray  convergence record
%   NFEval     evaluations used
%
% Source: V. Stanovov and E. Semenkin, L-SRTDE, C++ code released for the IEEE CEC 2024
% competition, https://github.com/VladimirStanovov/L-SRTDE_CEC-2024
% (GNU General Public License, version 3).
%
% MATLAB implementation (2026) after the C++ code named above, written for the study that this
% repository accompanies; it is not the code of the authors named above.  No difference from
% that code is known in parameters or update rules.  The bookkeeping differs:
% when the population shrinks, this file keeps the best individuals in their order, where the
% C++ code removes the worst one at a time (the sets kept can differ), and the evaluation
% budget is also checked inside a generation.  The file calls normrnd (Statistics and Machine
% Learning Toolbox).  It is distributed under the GNU General Public License, version 3
% (LICENSE_GPL-3.0.txt in the folder code/algorithms).

    %% Parameters (C++: Initialize)
    MemorySize = 5;
    PopSize = 20;                      % population size factor
    NIndsFront = PopSize * NVars;      % initial size of the front population
    NIndsFrontMax = NIndsFront;
    PopulSize = NIndsFront * 2;        % total size of the population arrays
    Left = -100;
    Right = 100;
    ResTsize2 = 1001;

    %% Recording points of the convergence record (C++: stepsFEval)
    stepsFEval = zeros(1, ResTsize2 - 1);
    for k = 1:(ResTsize2 - 1)
        stepsFEval(k) = floor(10000.0 / (ResTsize2 - 1) * NVars * k);
    end
    ResultsArray = zeros(1, ResTsize2);
    ResultsArray(ResTsize2) = MaxFEval;
    LastFEcount = 1;

    %% Initial population (C++: Initialize)
    Popul = Left + (Right - Left) * rand(PopulSize, NVars);
    FitArr = inf(PopulSize, 1);
    PopulFront = zeros(NIndsFront, NVars);
    FitArrFront = inf(NIndsFront, 1);

    %% Initial Cr memory
    MemoryCr = ones(1, MemorySize);
    MemoryIter = 1;
    SuccessRate = 0.5;

    NFEval = 0;
    globalbest = inf;
    globalbestinit = false;

    %% Evaluation of the initial population (C++: first part of MainCycle)
    for i = 1:NIndsFront
        FitArr(i) = cec17_test_func(Popul(i,:), NVars, func_num);
        NFEval = NFEval + 1;
        % FindNSaveBest
        if i == 1 || FitArr(i) <= globalbest
            globalbest = FitArr(i);
            globalbestinit = true;
        end
        % SaveBestValues
        [ResultsArray, LastFEcount] = saveBestValues(ResultsArray, stepsFEval, ...
            NFEval, globalbest, fopt, LastFEcount, MaxFEval, ResTsize2);
    end
    %% Sorting of the initial population and construction of PopulFront (C++: sorting part of MainCycle)
    [sortedFit, sortIdx] = sort(FitArr(1:NIndsFront));
    for i = 1:NIndsFront
        PopulFront(i,:) = Popul(sortIdx(i),:);
        FitArrFront(i) = sortedFit(i);
    end

    PFIndex = 1;  % MATLAB 1-based (C++: PFIndex=0)
    NIndsCurrent = NIndsFront;

    %% Main loop (C++: while(NFEval < MaxFEval))
    while NFEval < MaxFEval
        % mean and standard deviation of F (C++: meanF, sigmaF)
        meanF = 0.4 + tanh(SuccessRate * 5) * 0.25;
        sigmaF = 0.02;

        % sort the current population -> Indices (C++: qSort2int for FitArr)
        [~, Indices] = sort(FitArr(1:NIndsFront));

        % sort the front population -> Indices2 (C++: qSort2int for FitArrFront)
        [~, Indices2] = sort(FitArrFront(1:NIndsFront));

        % weights of the discrete distribution (C++: FitTemp2 + discrete_distribution)
        FitTemp2 = exp(-(0:NIndsFront-1)' / NIndsFront * 3);

        % size of the pbest pool (C++: psizeval)
        psizeval = max(2, floor(NIndsFront * 0.7 * exp(-SuccessRate * 7)));

        SuccessFilled = 0;
        tempSuccessCr = zeros(PopulSize, 1);
        FitDelta = zeros(PopulSize, 1);

        for IndIter = 1:NIndsFront
            if NFEval >= MaxFEval; break; end

            % choose the target individual at random (C++: TheChosenOne)
            TheChosenOne = randi(NIndsFront);
            MemoryCurrentIndex = randi(MemorySize);
            % choose prand among the best psizeval of the sorted population (C++: prand)
            prand = Indices(randi(psizeval));
            while prand == TheChosenOne
                prand = Indices(randi(psizeval));
            end

            % choose Rand1 from the front population with the discrete distribution (C++: ComponentSelectorFront)
            Rand1 = Indices2(discreteSample(FitTemp2));
            while Rand1 == prand
                Rand1 = Indices2(discreteSample(FitTemp2));
            end

            % choose Rand2 at random from the current population (C++: Rand2)
            Rand2 = Indices(randi(NIndsFront));
            while Rand2 == prand || Rand2 == Rand1
                Rand2 = Indices(randi(NIndsFront));
            end

            % draw F ~ N(meanF, sigmaF), limited to [0,1]
            F = -1;
            while F < 0 || F > 1
                F = normrnd(meanF, sigmaF);
            end

            % draw Cr ~ N(MemoryCr[idx], 0.05), limited to [0,1]
            Cr = normrnd(MemoryCr(MemoryCurrentIndex), 0.05);
            Cr = min(max(Cr, 0), 1);

            WillCrossover = randi(NVars);
            Trial = zeros(1, NVars);
            ActualCr = 0;

            % mutation and crossover (C++: inner loop over j)
            for j = 1:NVars
                if rand() < Cr || WillCrossover == j
                    Trial(j) = PopulFront(TheChosenOne,j) + ...
                        F * (Popul(prand,j) - PopulFront(TheChosenOne,j)) + ...
                        F * (PopulFront(Rand1,j) - Popul(Rand2,j));
                    % a component outside the interval is drawn again at random (C++: Random(Left,Right))
                    if Trial(j) < Left || Trial(j) > Right
                        Trial(j) = Left + (Right - Left) * rand();
                    end
                    ActualCr = ActualCr + 1;
                else
                    Trial(j) = PopulFront(TheChosenOne,j);
                end
            end
            ActualCr = ActualCr / NVars;

            % evaluate the trial individual
            TempFit = cec17_test_func(Trial, NVars, func_num);
            NFEval = NFEval + 1;

            % selection: the trial replaces the target if it is not worse (C++: if(TempFit <= FitArrFront[TheChosenOne]))
            if TempFit <= FitArrFront(TheChosenOne)
                SuccessFilled = SuccessFilled + 1;
                Popul(NIndsCurrent + SuccessFilled, :) = Trial;
                FitArr(NIndsCurrent + SuccessFilled) = TempFit;
                PopulFront(PFIndex, :) = Trial;
                FitArrFront(PFIndex) = TempFit;
                % FindNSaveBest
                if TempFit < globalbest
                    globalbest = TempFit;
                end
                tempSuccessCr(SuccessFilled) = ActualCr;
                FitDelta(SuccessFilled) = abs(FitArrFront(TheChosenOne) - TempFit);
                PFIndex = mod(PFIndex, NIndsFront) + 1;  % cyclic index
            end

            % SaveBestValues
            [ResultsArray, LastFEcount] = saveBestValues(ResultsArray, stepsFEval, ...
                NFEval, globalbest, fopt, LastFEcount, MaxFEval, ResTsize2);

        end
        % update the success rate (C++: SuccessRate)
        SuccessRate = SuccessFilled / NIndsFront;

        % linear population size reduction (C++: newNIndsFront)
        newNIndsFront = floor((4 - NIndsFrontMax) / MaxFEval * NFEval + NIndsFrontMax);
        newNIndsFront = max(newNIndsFront, 4);
        if newNIndsFront < NIndsFront
            % RemoveWorst: remove the worst individuals
            [~, worstOrder] = sort(FitArrFront(1:NIndsFront));
            keepIdx = worstOrder(1:newNIndsFront);
            keepIdx = sort(keepIdx);  % keep the relative order
            PopulFront(1:newNIndsFront,:) = PopulFront(keepIdx,:);
            FitArrFront(1:newNIndsFront) = FitArrFront(keepIdx);
            NIndsFront = newNIndsFront;
        end

        % update the Cr memory (C++: UpdateMemoryCr)
        if SuccessFilled > 0
            SCr = tempSuccessCr(1:SuccessFilled);
            W = FitDelta(1:SuccessFilled);
            SumWeight = sum(W);
            W = W / SumWeight;
            SumSquare = sum(W .* SCr .* SCr);
            SumLin = sum(W .* SCr);
            if abs(SumLin) > 1e-8
                meanWL = SumSquare / SumLin;
            else
                meanWL = 1.0;
            end
            MemoryCr(MemoryIter) = 0.5 * (meanWL + MemoryCr(MemoryIter));
            MemoryIter = mod(MemoryIter, MemorySize) + 1;
        end

        NIndsCurrent = NIndsFront + SuccessFilled;

        % merge the populations and keep the best (C++: if(NIndsCurrent > NIndsFront))
        if NIndsCurrent > NIndsFront
            [sortedFit, sortIdx] = sort(FitArr(1:NIndsCurrent));
            PopulTemp = Popul(sortIdx,:);
            NIndsCurrent = NIndsFront;
            Popul(1:NIndsCurrent,:) = PopulTemp(1:NIndsCurrent,:);
            FitArr(1:NIndsCurrent) = sortedFit(1:NIndsCurrent);
        end
    end

    bestfit = globalbest;
end

%% ========== Local functions ==========

function idx = discreteSample(weights)
% discrete sampling by weights (roulette-wheel selection)
    cumW = cumsum(weights);
    idx = find(cumW >= rand() * cumW(end), 1, 'first');
    if isempty(idx); idx = length(weights); end
end

function [RA, lastFC] = saveBestValues(RA, steps, NFE, gbest, fopt, lastFC, MaxFE, Rsize)
% record the best value at the recording points
    temp = gbest - fopt;
    if temp <= 1e-8 && RA(Rsize) == MaxFE
        RA(Rsize) = NFE;
    end
    for k = lastFC:(Rsize - 1)
        if NFE == steps(k)
            if temp <= 1e-8; temp = 0; end
            RA(k) = temp;
            lastFC = k;
        end
    end
end

