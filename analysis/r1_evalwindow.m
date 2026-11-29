function r1_evalwindow(tag, cellList)
% Alternative metric: every returned solution of the reference pipeline (arm P) re-evaluated on
% the held-out drive cycles of its bundle, using only the samples whose coulomb-counted SOC is
% at least 0.05 or 0.10.
% The run tables are read and not changed.
%
% The errors over all samples are recomputed as well and written next to the values of the run
% table (columns mean_test_rmse_recomputed and mean_test_rmse_run_table).
%
% Output: <R1_ROOT>/results/evalwindow_P_<tag>.csv
% Usage : r1_evalwindow('check', '59294,59485') writes results/evalwindow_P_check.csv for two cells
%         (cellList empty or omitted: all cells)

    root = getenv('R1_ROOT');
    H = r1_driver('--handles');
    if nargin < 2; cellList = ''; end
    wanted = strsplit(cellList, ',');
    cfg = H.complete_config(struct('arm_id', 'P', 'algorithms', {{'Original_RDEx'}}, 'jobs', struct([])));
    outDir = fullfile(root, 'results');
    if ~isfolder(outDir); [~, ~] = mkdir(outDir); end
    outCsv = fullfile(outDir, sprintf('evalwindow_P_%s.csv', tag));
    fid = fopen([outCsv '.partial'], 'w');
    rev = revision_tag(H);
    fprintf(fid, ['"arm_id","cell_id","temp_label","algorithm","seed","code_hash","config_digest","analysis_revision",' ...
        '"mean_test_rmse_recomputed","mean_test_rmse_run_table",' ...
        '"drive_short_rmse_soc05","drive_mid_rmse_soc05","drive_long_rmse_soc05","mean_test_rmse_soc05",' ...
        '"drive_short_rmse_soc10","drive_mid_rmse_soc10","drive_long_rmse_soc10","mean_test_rmse_soc10",' ...
        '"n_short","n_short_soc05","n_short_soc10","n_mid","n_mid_soc05","n_mid_soc10","n_long","n_long_soc05","n_long_soc10"\n']);
    files = dir(fullfile(root, 'runs', 'P', 'P__cell*.csv'));
    thresholds = [0.05, 0.10];
    nDone = 0;
    for fi = 1:numel(files)
        tok = regexp(files(fi).name, 'P__cell(\d+)__(\w+)\.csv$', 'tokens', 'once');
        cellId = tok{1}; tempLabel = tok{2};
        if ~isempty(cellList) && ~any(strcmp(wanted, cellId)); continue; end
        T = read_runs(fullfile(files(fi).folder, files(fi).name));
        data = load(fullfile(root, 'bundles', T.bundle{1}));
        base = H.attach_caches(H.build_public_dynamic_base(data), cfg);
        masks = cell(3, 2);
        counts = zeros(3, 3);
        for k = 1:3
            counts(k, 1) = base.tests(k).n;
            for m = 1:2
                masks{k, m} = base.tests(k).soc >= thresholds(m);      % unclipped coulomb-counted SOC, as in the training mask
                counts(k, m + 1) = nnz(masks{k, m});
            end
        end
        if any(counts(:, 3) < 100)
            error('R1:EvalWindow', 'A test record keeps fewer than 100 samples above SOC 0.10 (cell %s %s).', cellId, tempLabel);
        end
        for r = 1:numel(T.seed)
            if ~strcmp(T.status{r}, 'ok'); continue; end
            p = struct('R0', str2double(T.phen_R0{r}), 'R', vec(T.phen_R{r}), 'C', vec(T.phen_C{r}), 'tau', vec(T.phen_tau{r}));
            eFull = nan(1, 3); eMask = nan(3, 2);
            for k = 1:3
                err = H.simulate_cached(base.tests(k), p) - base.tests(k).voltage_v;
                eFull(k) = sqrt(mean(err.^2));
                for m = 1:2
                    eMask(k, m) = sqrt(mean(err(masks{k, m}).^2));
                end
            end
            fprintf(fid, '"P","%s","%s","%s","%s","%s","%s","%s","%.17g","%s"', cellId, tempLabel, T.algorithm{r}, T.seed{r}, ...
                T.code_hash{r}, T.config_digest{r}, rev, mean(eFull), T.mean_test_rmse{r});
            for m = 1:2
                fprintf(fid, ',"%.17g","%.17g","%.17g","%.17g"', eMask(1, m), eMask(2, m), eMask(3, m), mean(eMask(:, m)));
            end
            fprintf(fid, ',"%d","%d","%d","%d","%d","%d","%d","%d","%d"\n', counts(1, 1), counts(1, 2), counts(1, 3), ...
                counts(2, 1), counts(2, 2), counts(2, 3), counts(3, 1), counts(3, 2), counts(3, 3));
            nDone = nDone + 1;
        end
        fprintf('evaluation window: cell %s %s done (%d rows so far)\n', cellId, tempLabel, nDone);
    end
    fclose(fid);
    movefile([outCsv '.partial'], outCsv, 'f');
    fprintf('R1 EVALWINDOW DONE %s rows=%d\n', tag, nDone);
end

function tag = revision_tag(H)
    % <bytes>-<Adler-32> of this file
    [nBytes, adler] = H.file_adler32([mfilename('fullpath') '.m']);
    tag = sprintf('%d-%08x', nBytes, uint32(adler));
end

function T = read_runs(pathName)
    txt = strsplit(strtrim(fileread(pathName)), newline);
    head = split_line(txt{1});
    n = numel(txt) - 1;
    T = struct();
    for c = 1:numel(head)
        T.(head{c}) = cell(n, 1);
    end
    for k = 1:n
        f = split_line(txt{k + 1});
        if numel(f) ~= numel(head)
            error('R1:Csv', 'Row %d of %s has %d fields, expected %d.', k, pathName, numel(f), numel(head));
        end
        for c = 1:numel(head)
            T.(head{c}){k} = f{c};
        end
    end
end

function f = split_line(line)
    line = strtrim(line);
    line = line(2:end-1);
    f = strsplit(line, '","', 'CollapseDelimiters', false);
end

function v = vec(s)
    v = cellfun(@str2double, strsplit(s, ';'));
end
