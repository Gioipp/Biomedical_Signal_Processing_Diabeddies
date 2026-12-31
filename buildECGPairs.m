function pairs = buildECGPairs(selectedSubjects, rawRoot, lookbackSeconds, segmentLength)
% BUILDECGPAIRS Index complete, non-overlapping raw ECG segments by glucose label.
% FirstRow and LastRow are 1-based data rows in readtable(ECGFile).
validateattributes(lookbackSeconds, {'numeric'}, {'scalar','finite','positive'});
validateattributes(segmentLength, {'numeric'}, {'scalar','integer','positive'});

files = dir(fullfile(rawRoot, "**", "*.csv"));
paths = fullfile(string({files.folder})', string({files.name})');
keys = replace(paths, string(filesep), "/");
names = string({files.name})';
parts = cell(height(selectedSubjects), 1);

for s = 1:height(selectedSubjects)
    subset = string(selectedSubjects.Subset(s));
    id = string(selectedSubjects.SubjectID(s));
    prefix = "/" + erase(subset, "_subset") + "_subset";
    inSubject = (contains(keys, prefix + "/") | contains(keys, prefix + "_")) ...
        & contains(keys, "/" + id + "/");
    glucoseFile = paths(inSubject & strcmpi(names, "glucose.csv"));
    ecgFiles = paths(inSubject & endsWith(names, "_ECG.csv", 'IgnoreCase', true));
    assert(isscalar(glucoseFile) && ~isempty(ecgFiles), ...
        "Check glucose.csv and *_ECG.csv for %s/%s.", subset, id);

    [g, value] = readLabels(glucoseFile);
    starts = repmat({zeros(0,1)}, numel(g), 1);
    source = strings(numel(g), 1);
    for f = 1:numel(ecgFiles)
        [ms, row, origin] = readECGTimes(ecgFiles(f));
        if isempty(ms), continue; end
        labelMs = round(milliseconds(g - origin));
        candidates = find(labelMs >= ms(1)-2 & labelMs <= ms(end)+2);
        for j = candidates(:)'
            stop = lowerBound(ms, labelMs(j));  % first ECG row at or after label
            near = max(1,stop-1):min(numel(ms),stop);
            if ~any(abs(ms(near) - labelMs(j)) <= 2), continue; end

            left = labelMs(j) - 1000 * lookbackSeconds;
            if j > 1, left = max(left, labelMs(j-1)); end
            ix = lowerBound(ms, left):stop-1;
            if numel(ix) < segmentLength, continue; end

            % Split at a missing waveform row or a step outside 3-5 ms.
            dt = diff(ms(ix));
            cut = find(diff(row(ix)) ~= 1 | dt < 3 | dt > 5);
            edges = [1; cut(:)+1; numel(ix)+1];
            first = zeros(0,1);
            for r = 1:numel(edges)-1
                indices = edges(r):segmentLength:(edges(r+1)-segmentLength);
                first = [first; reshape(row(ix(indices)), [], 1)]; %#ok<AGROW>
            end
            % Overlapping session files: use one source per glucose timestamp.
            if numel(first) > numel(starts{j})
                starts{j} = first;
                source(j) = ecgFiles(f);
            end
        end
    end

    counts = cellfun(@numel, starts);
    label = repelem((1:numel(g))', counts);
    firstRow = reshape(vertcat(starts{:}), [], 1);
    n = numel(firstRow);
    parts{s} = table(repmat(subset,n,1), repmat(id,n,1), source(label), ...
        g(label), value(label), firstRow, firstRow + segmentLength - 1, ...
        'VariableNames', {'Subset','SubjectID','ECGFile','GlucoseTime', ...
        'GlucoseValue','FirstRow','LastRow'});
    fprintf("%s/%s: %d pairs\n", subset, id, n);
end
pairs = vertcat(parts{:});
end

function [g, value] = readLabels(file)
opts = detectImportOptions(file);
opts.SelectedVariableNames = ["date","time","glucose"];
opts = setvartype(opts, ["date","time"], "string");
opts = setvartype(opts, "glucose", "double");
G = readtable(file, opts);
clock = strip(G.time);
short = count(clock, ":") == 1;
clock(short) = clock(short) + ":00";
stamp = datetime(strip(G.date) + " " + clock, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
ok = ~isnat(stamp) & isfinite(G.glucose);
[g, ~, group] = unique(stamp(ok));
value = G.glucose(ok);
if isempty(g), return; end
% Repeated identical labels count once. Flag contradictory labels for review.
assert(all(splitapply(@(v) all(v == v(1)), value, group)), ...
    "Conflicting glucose values at the same timestamp in %s.", file);
value = splitapply(@(v) v(1), value, group);
end

function [ms, row, origin] = readECGTimes(file)
[~, name] = fileparts(file);
origin = datetime(extractBefore(string(name), "_ECG"), ...
    'InputFormat', 'yyyy_MM_dd-HH_mm_ss');
opts = detectImportOptions(file);
opts.SelectedVariableNames = ["Time","EcgWaveform"];
opts = setvartype(opts, "Time", "string");
one = opts;
one.DataLines = repmat(opts.DataLines(1,1), 1, 2);
sample = readtable(file, one);
ms = []; row = [];
if isempty(sample), return; end
day = extractBefore(strip(sample.Time(1)), " ");
fmt = "dd/MM/yyyy";
ambiguous = string(origin, fmt) == string(origin, "MM/dd/yyyy");
if ~ambiguous && day == string(origin, "MM/dd/yyyy")
    fmt = "MM/dd/yyyy";
end
assert(day == string(origin, fmt), "Check the ECG date format in %s.", file);
opts = setvartype(opts, "EcgWaveform", "double");
E = readtable(file, opts);
if ambiguous
    % If the session crosses midnight, the next day distinguishes the formats.
    dates = extractBefore(strip(E.Time), " ");
    next = find(~ismissing(dates) & dates ~= day, 1);
    if ~isempty(next) && dates(next) == string(origin + days(1), "MM/dd/yyyy")
        fmt = "MM/dd/yyyy";
    end
end
E.Time = datetime(E.Time, 'InputFormat', fmt + " HH:mm:ss.SSS");
row = find(~isnat(E.Time) & isfinite(E.EcgWaveform));
ms = round(milliseconds(E.Time(row) - origin));
assert(issorted(ms), "Check nonchronological ECG timestamps in %s.", file);
end

function i = lowerBound(sortedValues, target)
% First index at or above target (one past the end if none).
lo = 1; hi = numel(sortedValues) + 1;
while lo < hi
    mid = floor((lo + hi) / 2);
    if sortedValues(mid) < target
        lo = mid + 1;
    else
        hi = mid;
    end
end
i = lo;
end
