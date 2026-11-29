function [bestfit, ResultsArray, NFEval] = RDEx(NVars, func_num, MaxFEval, fopt)
% RDEx  MATLAB implementation after RDEx-SOP, the entry for bound-constrained single-objective
% problems of the IEEE CEC 2025 competition on numerical optimization.
%
%   NVars      problem dimension
%   func_num   index handed on to the objective, cec17_test_func(x, NVars, func_num)
%   MaxFEval   evaluation budget
%   fopt       known optimum, subtracted from the values of the convergence record
%   bestfit    best objective value found
%   ResultsArray  convergence record
%   NFEval     evaluations used
%
% Source: S. Tao, Y. Yang, R. Zhao, K. Wang, S. Liu and S. Gao, RDEx-SOP (arXiv:2603.27089);
% C++ code released for the competition, https://github.com/SichenTao/RDEx
% Copyright (c) 2025 Sichen Tao, Yifei Yang, Ruihan Zhao, Kaiyu Wang, Sicheng Liu, Shangce Gao;
% MIT License, see LICENSE_RDEx_MIT.txt in this folder.
% RDEx-SOP improves L-SRTDE by V. Stanovov and E. Semenkin,
% https://github.com/VladimirStanovov/L-SRTDE_CEC-2024 (GNU General Public License, version 3).
%
% MATLAB implementation (2026) after the C++ code of the competition entry (commit
% 644e33489db8b5bb4af4175b96f63ccaa3326d07 of the repository above), written for the study that
% this repository accompanies; it is not the code of the authors named above.  Parameter values
% are those of the competition entry (local perturbation with probability 0.4).  Known
% differences from that code:
%   (1) the exploitation branch is selected by Rand_EB*(1 - NFEval/MaxFEval) < EB_hybrid_rate
%       with a real-valued quotient, where the C++ code divides two integers (zero until the
%       budget is used up).  With t the fraction of the budget used and q the adaptive rate of
%       the branch, the C++ code never takes the branch before t = 0.7 and takes it with
%       probability q for 0.7 <= t < 1; this file takes it whenever 2(1 - t) < q before
%       t = 0.7 and with probability min(1, q/(1 - t)) for 0.7 <= t < 1 (at t = 1 the test
%       of both is 0 < q);
%   (2) the crossover memory is updated with a weighted arithmetic mean, where the C++ code uses
%       the weighted Lehmer mean; with all weights zero the value is not a number, where the
%       C++ function returns one;
%   (3) the sizes of the two elite pools and of the shrinking population are rounded, where the
%       C++ code truncates;
%   (4) the population is reordered by fitness at initialization and when it shrinks, where the
%       C++ code keeps the order of the remaining individuals.
% The file calls normrnd (Statistics and Machine Learning Toolbox).  It is distributed under the
% GNU General Public License, version 3 (LICENSE_GPL-3.0.txt in the folder code/algorithms),
% with the notice of the MIT License retained.

    %% Parameters
    EB_hybrid_rate_init = 0.7;
    MemorySize = 5;
    PopSize_init = 18 * NVars;  % initial population size = 18*D
    Left = -100;
    Right = 100;
    ResTsize2 = 1001;  % number of recording points

    %% Recording points of the convergence record
    stepsFEval = zeros(1, ResTsize2 - 1);
    for k = 1:(ResTsize2 - 1)
        stepsFEval(k) = round(10000.0 / (ResTsize2 - 1) * NVars * k);
    end
    ResultsArray = zeros(1, ResTsize2);
    ResultsArray(ResTsize2) = MaxFEval;  % the last entry holds the evaluations used when the target accuracy is reached
    LastFEcount = 1;

    %% Initial population
    NIndsFront = PopSize_init;
    NIndsFrontMax = PopSize_init;
    PopulSize = PopSize_init * 2;

    Popul = Left + (Right - Left) * rand(PopulSize, NVars);
    FitArr = inf(PopulSize, 1);
    PopulFront = zeros(NIndsFront, NVars);
    FitArrFront = inf(NIndsFront, 1);

    %% Initial memories
    MemoryCr = ones(1, MemorySize);
    MemoryF = ones(1, MemorySize);
    MemoryIdx = 1;  % write index of the memories
    SuccessRate = 0.5;
    EB_hybrid_rate = EB_hybrid_rate_init;

    NFEval = 0;
    globalbest = inf;
    globalbestinit = false;

    %% Evaluation of the initial population
    for i = 1:NIndsFront
        FitArr(i) = cec17_test_func(Popul(i,:), NVars, func_num);
        NFEval = NFEval + 1;
        if ~globalbestinit || FitArr(i) < globalbest
            globalbest = FitArr(i);
            globalbestinit = true;
        end
        ResultsArray = saveBestValues(ResultsArray, stepsFEval, NFEval, ...
            globalbest, fopt, LastFEcount, MaxFEval, ResTsize2);
    end

    %% Sorting of the initial population
    [~, sortIdx] = sort(FitArr(1:NIndsFront));
    Popul(1:NIndsFront,:) = Popul(sortIdx,:);
    FitArr(1:NIndsFront) = FitArr(sortIdx);

    for i = 1:NIndsFront
        PopulFront(i,:) = Popul(i,:);
        FitArrFront(i) = FitArr(i);
    end
    FitMass = FitArrFront(1:NIndsFront);

    PFIndex = 1;  % MATLAB 1-based
    NIndsCurrent = NIndsFront;
    EB_hybrid_flag = zeros(NIndsFrontMax, 1);
    FitTemp = zeros(NIndsFrontMax, 1);

    %% Main loop
    while NFEval < MaxFEval
        meanF = 0.4 + tanh(SuccessRate * 5) * 0.25;
        sigmaF = 0.02;

        % sort the current population
        [~, Indices] = sort(FitArr(1:NIndsFront));
        [~, Indices2] = sort(FitArrFront(1:NIndsFront));

        % weights of the discrete distribution (for selection)
        FitTemp2 = exp(-(0:NIndsFront-1)' / NIndsFront * 3);

        % size of the pbest pool
        psizeval = max(2, round(NIndsFront * 0.7 * exp(-SuccessRate * 7)));
        FitTemp_prand = 3.0 * (NIndsFront:-1:1)';
        psizeval2 = round(NIndsFront * 0.17 * (1 - 0.5 * NFEval / MaxFEval));
        if psizeval2 <= 1; psizeval2 = 2; end

        SuccessFilled = 0;
        tempSuccessCr = zeros(PopulSize, 1);
        tempSuccessF = zeros(PopulSize, 1);
        FitDelta = zeros(PopulSize, 1);

        for IndIter = 1:NIndsFront
            TheChosenOne = randi(NIndsFront);
            MemoryCurrentIndex = randi(MemorySize);
            MemoryCurrentIndex2 = randi(MemorySize + 1);

            % choose prand, Rand1, Rand2
            prand = Indices(randi(psizeval));
            while prand == TheChosenOne
                prand = Indices(randi(psizeval));
            end
            Rand1 = Indices2(discreteSample(FitTemp2));
            while Rand1 == prand
                Rand1 = Indices2(discreteSample(FitTemp2));
            end
            Rand2 = Indices(randi(NIndsFront));
            while Rand2 == prand || Rand2 == Rand1
                Rand2 = Indices(randi(NIndsFront));
            end

            % draw F and Cr
            F = -1;
            while F < 0 || F > 1
                F = normrnd(meanF, sigmaF);
            end
            Cr = normrnd(MemoryCr(MemoryCurrentIndex), 0.05);
            Cr = min(max(Cr, 0), 1);

            WillCrossover = randi(NVars);

            % decision for the exploitation branch (EB)
            Rand_EB = rand();
            if NFEval / MaxFEval < 0.7
                Rand_EB = 2;
            end

            Trial = zeros(1, NVars);
            ActualCr = 0;

            if (Rand_EB * (1 - NFEval / MaxFEval)) < EB_hybrid_rate
                % === exploitation branch ===
                EB_hybrid_flag(TheChosenOne) = 1;

                % choose prand, Rand1, Rand2 again (from other distributions)
                prand = Indices(discreteSampleN(FitTemp_prand(1:psizeval2)));
                while prand == TheChosenOne
                    prand = Indices(discreteSampleN(FitTemp_prand(1:psizeval2)));
                end
                Rand1 = Indices2(discreteSample(FitTemp_prand));
                while Rand1 == prand
                    Rand1 = Indices2(discreteSample(FitTemp_prand));
                end
                Rand2 = Indices(discreteSample(FitTemp_prand));
                while Rand2 == prand || Rand2 == Rand1
                    Rand2 = Indices(discreteSample(FitTemp_prand));
                end

                % EB ordering: best, medium and worst of the three
                [ord_best, ord_medium, ord_worst] = EB_order_func(...
                    Popul(prand,:), FitArr(prand), ...
                    PopulFront(Rand1,:), FitArrFront(Rand1), ...
                    Popul(Rand2,:), FitArr(Rand2));

                % draw F (Cauchy distribution)
                if MemoryCurrentIndex2 <= MemorySize
                    F = cauchyrnd(MemoryF(MemoryCurrentIndex2), 0.1);
                    while F < 0; F = cauchyrnd(MemoryF(MemoryCurrentIndex2), 0.1); end
                else
                    F = cauchyrnd(0.9, 0.1);
                    while F < 0; F = cauchyrnd(0.9, 0.1); end
                end
                if F > 1; F = 1; end
                if NFEval / MaxFEval < 0.6 && F > 0.7; F = 0.7; end

                % draw Cr
                if MemoryCurrentIndex2 <= MemorySize
                    if MemoryCr(MemoryCurrentIndex2) < 0
                        Cr = 0;
                    else
                        Cr = normrnd(MemoryCr(MemoryCurrentIndex2), 0.1);
                    end
                else
                    Cr = normrnd(0.9, 0.1);
                end
                Cr = min(max(Cr, 0), 1);
                if NFEval / MaxFEval < 0.25; Cr = max(Cr, 0.7); end
                if NFEval / MaxFEval < 0.5; Cr = max(Cr, 0.6); end

                perturbation = rand() < 0.4;
                for j = 1:NVars
                    if rand() < Cr || WillCrossover == j
                        Trial(j) = PopulFront(TheChosenOne,j) + ...
                            F * (ord_best(j) - PopulFront(TheChosenOne,j)) + ...
                            F * (ord_medium(j) - ord_worst(j));
                        if Trial(j) < Left || Trial(j) > Right
                            Trial(j) = Left + (Right - Left) * rand();
                        end
                        ActualCr = ActualCr + 1;
                    else
                        if perturbation
                            Trial(j) = cauchyrnd(PopulFront(TheChosenOne,j), 0.1);
                        else
                            Trial(j) = PopulFront(TheChosenOne,j);
                        end
                    end
                end
            else
                % === basic differential-evolution branch ===
                EB_hybrid_flag(TheChosenOne) = 0;
                perturbation = rand() < 0.4;
                for j = 1:NVars
                    if rand() < Cr || WillCrossover == j
                        Trial(j) = PopulFront(TheChosenOne,j) + ...
                            F * (Popul(prand,j) - PopulFront(TheChosenOne,j)) + ...
                            F * (PopulFront(Rand1,j) - Popul(Rand2,j));
                        if Trial(j) < Left || Trial(j) > Right
                            Trial(j) = Left + (Right - Left) * rand();
                        end
                        ActualCr = ActualCr + 1;
                    else
                        if perturbation
                            Trial(j) = cauchyrnd(PopulFront(TheChosenOne,j), 0.1);
                        else
                            Trial(j) = PopulFront(TheChosenOne,j);
                        end
                    end
                end
            end

            ActualCr = ActualCr / NVars;
            TempFit = cec17_test_func(Trial, NVars, func_num);
            NFEval = NFEval + 1;
            FitTemp(TheChosenOne) = TempFit;

            if TempFit <= FitArrFront(TheChosenOne)
                SuccessFilled = SuccessFilled + 1;
                Popul(NIndsCurrent + SuccessFilled, :) = Trial;
                FitArr(NIndsCurrent + SuccessFilled) = TempFit;
                PopulFront(PFIndex, :) = Trial;
                FitArrFront(PFIndex) = TempFit;
                if TempFit < globalbest
                    globalbest = TempFit;
                end
                tempSuccessCr(SuccessFilled) = ActualCr;
                tempSuccessF(SuccessFilled) = F;
                FitDelta(SuccessFilled) = abs(FitArrFront(TheChosenOne) - TempFit);
                PFIndex = mod(PFIndex, NIndsFront) + 1;
            end
            ResultsArray = saveBestValues(ResultsArray, stepsFEval, NFEval, ...
                globalbest, fopt, LastFEcount, MaxFEval, ResTsize2);
        end

        % update the rate of the exploitation branch
        FitTemp_update = FitTemp(1:NIndsFront);
        EB_hybrid_rate = updateEB(EB_hybrid_flag, FitMass, FitTemp_update, ...
            NIndsFront, EB_hybrid_rate_init);
        FitMass = FitArrFront(1:NIndsFront);

        % update the success rate
        SuccessRate = SuccessFilled / NIndsFront;

        % linear population size reduction
        newNIndsFront = round((4 - NIndsFrontMax) / MaxFEval * NFEval + NIndsFrontMax);
        newNIndsFront = max(newNIndsFront, 4);
        if newNIndsFront < NIndsFront
            [FitArrFront, PopulFront, FitMass] = removeWorst(...
                FitArrFront, PopulFront, FitMass, NIndsFront, newNIndsFront, NVars);
            NIndsFront = newNIndsFront;
        end

        % update the memories
        if SuccessFilled > 0
            [MemoryCr, MemoryF, MemoryIdx] = updateMemory(MemoryCr, MemoryF, ...
                tempSuccessCr(1:SuccessFilled), tempSuccessF(1:SuccessFilled), ...
                FitDelta(1:SuccessFilled), MemorySize, MemoryIdx);
        end

        NIndsCurrent = NIndsFront + SuccessFilled;

        % if there are successful individuals, merge and keep the best
        if NIndsCurrent > NIndsFront
            [FitArr_sorted, sortIdx] = sort(FitArr(1:NIndsCurrent));
            PopulSorted = Popul(sortIdx, :);
            NIndsCurrent = NIndsFront;
            Popul(1:NIndsCurrent, :) = PopulSorted(1:NIndsCurrent, :);
            FitArr(1:NIndsCurrent) = FitArr_sorted(1:NIndsCurrent);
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

function idx = discreteSampleN(weights)
% discrete sampling by weights (for the smaller pool)
    cumW = cumsum(weights);
    idx = find(cumW >= rand() * cumW(end), 1, 'first');
    if isempty(idx); idx = length(weights); end
end

function r = cauchyrnd(mu, sigma)
% random number from a Cauchy distribution
    r = mu + sigma * tan(pi * (rand() - 0.5));
end

function [best, medium, worst] = EB_order_func(pos1, fit1, pos3, fit3, pos4, fit4)
% order three vectors by fitness; returns the best, medium and worst vector
    fits = [fit1, fit3, fit4];
    vecs = {pos1, pos3, pos4};
    [~, idx] = sort(fits);
    best = vecs{idx(1)};
    medium = vecs{idx(2)};
    worst = vecs{idx(3)};
end

function EB_rate = updateEB(EB_flag, FitMass, FitTemp, NInds, EB_init)
% update the rate of the exploitation branch
    SumEB = 0;
    SumOrigin = 0;
    for i = 1:NInds
        if EB_flag(i) == 1
            if FitTemp(i) <= FitMass(i)
                SumEB = SumEB + (FitMass(i) - FitTemp(i));
            end
        else
            if FitTemp(i) <= FitMass(i)
                SumOrigin = SumOrigin + (FitMass(i) - FitTemp(i));
            end
        end
    end
    if SumEB ~= 0 && SumOrigin ~= 0
        EB_rate = SumEB / (SumEB + SumOrigin);
        EB_rate = min(max(EB_rate, 0), 1);
    else
        EB_rate = EB_init;
    end
end

function [FitArr, Popul, FitMass] = removeWorst(FitArr, Popul, FitMass, NInds, newNInds, NVars)
% remove the individual with the worst fitness
    [~, idx] = sort(FitArr(1:NInds));
    FitArr(1:newNInds) = FitArr(idx(1:newNInds));
    Popul(1:newNInds,:) = Popul(idx(1:newNInds),:);
    FitMass(1:newNInds) = FitMass(idx(1:newNInds));
    FitArr = FitArr(1:newNInds);
    Popul = Popul(1:newNInds,:);
    FitMass = FitMass(1:newNInds);
end

function [MemCr, MemF, memIdx] = updateMemory(MemCr, MemF, SCr, SF, FitDelta, MemSize, memIdx)
% update the memories of Cr (weighted arithmetic mean, difference (2) of the header) and F (weighted Lehmer mean)
    W = FitDelta / sum(FitDelta);
    % weighted arithmetic mean for Cr
    newCr = 0.5 * (sum(W .* SCr) + MemCr(memIdx));
    % weighted Lehmer mean for F
    SumSq = sum(W .* SF .* SF);
    SumLin = sum(W .* SF);
    if abs(SumLin) > 1e-8
        newF = SumSq / SumLin;
    else
        newF = 1.0;
    end
    MemCr(memIdx) = newCr;
    MemF(memIdx) = newF;
    memIdx = mod(memIdx, MemSize) + 1;
end

function RA = saveBestValues(RA, steps, NFE, gbest, fopt, ~, MaxFE, Rsize)
% record the best value at the recording points
    temp = gbest - fopt;
    if temp <= 1e-8 && RA(Rsize) == MaxFE
        RA(Rsize) = NFE;
    end
    for k = 1:(Rsize - 1)
        if NFE == steps(k)
            if temp <= 1e-8; temp = 0; end
            RA(k) = temp;
        end
    end
end
