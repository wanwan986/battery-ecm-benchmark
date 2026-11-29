function r1_rawtest(tag, cellList)
% Alternative metric: every returned solution of the reference pipeline (arm P) re-evaluated on
% the three held-out drive cycles at their stored sampling interval of 0.1 s.
% The run tables are read and not changed.
%
% The model evaluation is the driver's own simulator (simulate_cached) applied to the reported
% phenotype; only the test records differ (undecimated, from bundles_rawtest).
%
% Output: <R1_ROOT>/results/rawtest_P_<tag>.csv
% Usage : r1_rawtest('check', '59294,59485') writes results/rawtest_P_check.csv for two cells
%         (cellList empty or omitted: all cells)

    root = getenv('R1_ROOT');
    H = r1_driver('--handles');
    if nargin < 2; cellList = ''; end
    wanted = strsplit(cellList, ',');
    cfg = H.complete_config(struct('arm_id', 'P', 'algorithms', {{'Original_RDEx'}}, 'jobs', struct([])));
    outDir = fullfile(root, 'results');
    if ~isfolder(outDir); [~, ~] = mkdir(outDir); end
    outCsv = fullfile(outDir, sprintf('rawtest_P_%s.csv', tag));
    fid = fopen([outCsv '.partial'], 'w');
    rev = revision_tag(H);
    fprintf(fid, '"arm_id","cell_id","temp_label","algorithm","seed","code_hash","config_digest","analysis_revision","drive_short_rmse_raw","drive_mid_rmse_raw","drive_long_rmse_raw","mean_test_rmse_raw","mean_test_rmse_decimated","n_short","n_mid","n_long"\n');
    files = dir(fullfile(root, 'runs', 'P', 'P__cell*.csv'));
    nDone = 0;
    for fi = 1:numel(files)
        tok = regexp(files(fi).name, 'P__cell(\d+)__(\w+)\.csv$', 'tokens', 'once');
        cellId = tok{1}; tempLabel = tok{2};
        if ~isempty(cellList) && ~any(strcmp(wanted, cellId)); continue; end
        T = read_runs(fullfile(files(fi).folder, files(fi).name));
        data = load(fullfile(root, 'bundles_rawtest', sprintf('rawtest_%s_%s.mat', cellId, lower(tempLabel))));
        base = H.attach_caches(H.build_public_dynamic_base(data), cfg);
        for r = 1:numel(T.seed)
            if ~strcmp(T.status{r}, 'ok'); continue; end
            p = struct('R0', str2double(T.phen_R0{r}), 'R', vec(T.phen_R{r}), 'C', vec(T.phen_C{r}), 'tau', vec(T.phen_tau{r}));
            e = nan(1, 3);
            for k = 1:3
                pred = H.simulate_cached(base.tests(k), p);
                e(k) = sqrt(mean((pred - base.tests(k).voltage_v).^2));
            end
            % code hash, configuration digest and the error on the thinned records are copied from the run
            % table, so that every row can be matched to its run
            fprintf(fid, '"P","%s","%s","%s","%s","%s","%s","%s","%.17g","%.17g","%.17g","%.17g","%s","%d","%d","%d"\n', cellId, tempLabel, ...
                T.algorithm{r}, T.seed{r}, T.code_hash{r}, T.config_digest{r}, rev, e(1), e(2), e(3), mean(e), T.mean_test_rmse{r}, ...
                base.tests(1).n, base.tests(2).n, base.tests(3).n);
            nDone = nDone + 1;
        end
        fprintf('raw-rate evaluation: cell %s %s done (%d rows so far)\n', cellId, tempLabel, nDone);
    end
    fclose(fid);
    movefile([outCsv '.partial'], outCsv, 'f');
    fprintf('R1 RAWTEST DONE %s rows=%d\n', tag, nDone);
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
