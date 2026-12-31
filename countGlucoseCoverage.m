function coverage = countGlucoseCoverage(selectedSubjects, rawRoot)
% Count distinct glucose timestamps with a valid ECG sample within 2 ms.
% Input: step 01 table (Subset, SubjectID) and the raw D1NAMO directory.
% Includes manual and CGM measurements. Prints per-subject and cohort counts.

assert(isfolder(rawRoot), "Raw data directory does not exist: %s", rawRoot);
coverage = selectedSubjects(:, ["Subset","SubjectID"]);
assert(height(unique(coverage)) == height(coverage), "Duplicate subjects in input.");
allFiles = dir(fullfile(rawRoot, "**", "*.csv"));
paths = fullfile(string({allFiles.folder}), string({allFiles.name}));
paths = replace(paths, string(filesep), "/");
names = string({allFiles.name});
coverage.GlucoseTimes = zeros(height(coverage),1);
coverage.WithECG = zeros(height(coverage),1);

for k = 1:height(coverage)
    group = lower(string(coverage.Subset(k)));
    id = string(coverage.SubjectID(k));
    if isfinite(str2double(id))
        id = compose("%03d", str2double(id));
    end
    group = erase(group, "_subset");
    % Handles merged folders and the separate official download archives.
    inGroup = contains(lower(paths), "/" + group + "_subset/") | ...
              contains(lower(paths), "/" + group + "_subset_");
    inSubject = inGroup & contains(paths, "/" + id + "/");
    glucoseFiles = paths(inSubject & strcmpi(names, "glucose.csv"));
    ecgFiles = paths(inSubject & endsWith(names, "_ECG.csv", "IgnoreCase", true));
    assert(numel(glucoseFiles) == 1, ...
        "Expected one glucose.csv for %s/%s, found %d.", group, id, numel(glucoseFiles));
    assert(~isempty(ecgFiles), "Missing ECG files for %s/%s under %s.", group, id, rawRoot);

    opts = detectImportOptions(glucoseFiles);
    opts = setvartype(opts, ["date","time"], "string");
    opts = setvartype(opts, "glucose", "double");
    G = readtable(glucoseFiles, opts);
    valid = isfinite(G.glucose) & ~ismissing(G.date) & ~ismissing(G.time);
    clock = strip(G.time(valid));
    minutesOnly = count(clock, ":") == 1;
    clock(minutesOnly) = clock(minutesOnly) + ":00";
    t = unique(datetime(strip(G.date(valid)) + " " + clock, ...
        "InputFormat","yyyy-MM-dd HH:mm:ss"));
    t = t(~isnat(t));
    covered = false(size(t));
    for f = ecgFiles
        if all(covered), break; end
        ds = tabularTextDatastore(f, "Delimiter", ",", "ReadVariableNames", true);
        ds.SelectedVariableNames = {'Time','EcgWaveform'};
        ds.SelectedFormats = {'%q','%f'};
        ds.ReadSize = 250000;
        while hasdata(ds) && ~all(covered)
            block = read(ds);
            stamp = string(block.Time(isfinite(block.EcgWaveform)));
            e = datetime(stamp, "InputFormat", "dd/MM/yyyy HH:mm:ss.SSS");
            e = e(~isnat(e));
            if isempty(e), continue; end
            % Integer milliseconds avoid floating-point boundary comparisons.
            origin = e(1);
            ms = unique(round(milliseconds(e - origin)));
            q = round(milliseconds(t - origin));
            idx = find(~covered & q >= ms(1)-2 & q <= ms(end)+2);
            if isempty(idx), continue; end
            if isscalar(ms)
                nearest = ms;
            else
                nearest = interp1(ms, ms, q(idx), "nearest", "extrap");
            end
            covered(idx) = abs(q(idx)-nearest) <= 2;
        end
    end
    coverage.GlucoseTimes(k) = numel(t);
    coverage.WithECG(k) = nnz(covered);
    fprintf("%s/%s: %d of %d timestamps covered\n", group, id, nnz(covered), numel(t));
end
coverage.WithoutECG = coverage.GlucoseTimes - coverage.WithECG;
fprintf("Cohort: %d of %d glucose timestamps have ECG coverage.\n", ...
    sum(coverage.WithECG), sum(coverage.GlucoseTimes));
end
