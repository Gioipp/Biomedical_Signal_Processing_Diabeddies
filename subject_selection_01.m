%% 01 - Subject selection - D1NAMO dataset
% This script identifies and selects subjects based on their physical
% activity, estimated from three-axis accelerometer recordings.
% Motion is quantified using an RMS score over non-overlapping 5-second
% windows and classified using an empirically determined threshold.
% The objective is to limit the influence of strenuous physical activity
% on the ECG signals used for blood glucose estimation.
% The final cohort is saved in "selected_subjects.mat" and the
% ECG-Glucose pairs in "ecg_glucose_pairs.mat"

clear; clc; close all;

%% Parameters
Fs = 100; % observed sampling frequency from the data
windowSeconds = 5; 
T = 40; % Threshold on motion RMS determined thanks to the "subject_exploration.m" script

%% Dataset exploration
dataRoot = fullfile("data", "raw", "D1NAMO");
files = dir(fullfile(dataRoot, "**", "*_Accel.csv")); % find all the accelerometer data 

%% Recording table
% We create a table containing all the information of the recordings, one
% row per recording
nRecordings = numel(files);

recordings = table('Size', [nRecordings, 4], ...
    'VariableTypes', ["string", "string", "string", "string"], ...
    'VariableNames', ["Subset", "SubjectID", "Session", "FilePath"]);

for k = 1:nRecordings

    parts = split(string(files(k).folder), filesep);

    recordings.Subset(k)    = parts(end-3);
    recordings.SubjectID(k) = parts(end-2);
    recordings.Session(k)   = parts(end);

    recordings.FilePath(k) = fullfile(files(k).folder, files(k).name);

end

% Counting the subjects and their recordings 
subjectCounts = groupsummary(recordings, ["Subset", "SubjectID"]);
disp(subjectCounts)

%% Processing of all accelerometer recordings

% Extending the recording table to hold the RMS scores
recordings.ValidWindows = zeros(nRecordings, 1);
recordings.HighMotionWindows = zeros(nRecordings, 1);
recordings.HighMotionPercentage = nan(nRecordings, 1);

axisNames = ["Vertical", "Lateral", "Sagittal"];

for k = 1:nRecordings

    fprintf("Processing recording %d/%d\n", k, nRecordings);

    % Import acceleration data
    opts = detectImportOptions(recordings.FilePath(k));
    opts = setvaropts(opts, "Time", ...
        "InputFormat", "MM/dd/uuuu HH:mm:ss.SSS");
    opts.SelectedVariableNames = ["Time", axisNames];

    accel = readtable(recordings.FilePath(k), opts);

    if isempty(accel)
        continue
    end

    t = seconds(accel.Time - accel.Time(1));
    A = double(accel{:, axisNames});

    % Compute motion scores
    [~, score] = scoreAccelWindows(A, t, Fs, windowSeconds);

    % Identify valid and high-motion windows
    valid = isfinite(score);
    highMotion = valid & (score > T);

    % Store recording-level results
    recordings.ValidWindows(k) = sum(valid);
    recordings.HighMotionWindows(k) = sum(highMotion);
    recordings.HighMotionPercentage(k) = ...
        100 * sum(highMotion) / sum(valid);

end

%% Subject-level aggregation

subjects = groupsummary(recordings, ...
    ["Subset", "SubjectID"], "sum", ...
    ["ValidWindows", "HighMotionWindows"]);

subjects = renamevars(subjects, ...
    ["GroupCount", "sum_ValidWindows", "sum_HighMotionWindows"], ...
    ["nRecordings", "ValidWindows", "HighMotionWindows"]);

subjects.HighMotionPercentage = ...
    100 * subjects.HighMotionWindows ./ subjects.ValidWindows;

subjects.ValidHours = ...
    subjects.ValidWindows * windowSeconds / 3600;

subjects = sortrows(subjects, "HighMotionPercentage", "ascend");
disp(subjects)

%% Optional : Visualization of the cohort in an horizontal bar chart  

% subjectKeys = subjects.Subset + "/" + subjects.SubjectID;
% selectedKeys = selectedSubjects.Subset + "/" + ...
%     selectedSubjects.SubjectID;
% 
% subjects.Selected = ismember(subjectKeys, selectedKeys);
% 
% figure
% b = barh(subjects.HighMotionPercentage);
% b.FaceColor = "flat";
% 
% b.CData = repmat([0.7 0.7 0.7], height(subjects), 1);
% b.CData(subjects.Selected, :) = ...
%     repmat([0.2 0.6 0.4], sum(subjects.Selected), 1);
% 
% yticks(1:height(subjects))
% yticklabels(subjects.Subset + " - " + subjects.SubjectID)
% 
% set(gca, "YDir", "reverse", "TickLabelInterpreter", "none")
% xlabel("High-motion windows (%)")
% title("Accelerometer-based subject selection")
% grid on

%% Saving the results
save("subject_motion_results.mat", ...
"recordings", "subjects", "Fs", "windowSeconds", "T");

%% Final subject selection

% Exclude subjects without valid motion measurements
eligible = subjects(isfinite(subjects.HighMotionPercentage), :);

% Separate the two subsets
diabetes = eligible(eligible.Subset == "diabetes_subset", :);
healthy = eligible(eligible.Subset == "healthy_subset", :);

% Rank subjects by increasing high-motion percentage
diabetes = sortrows(diabetes, "HighMotionPercentage");
healthy = sortrows(healthy, "HighMotionPercentage");

% Select subjects according to the paper's cohort composition
selectedSubjects = [diabetes(1:6, :); healthy(1:5, :)];

disp(selectedSubjects)

% Saving the final cohort
save("selected_subjects.mat", "selectedSubjects", ...
    "subjects", "Fs", "windowSeconds", "T");

%% Pair raw ECG segments with glucose measurements
load("selected_subjects.mat", "selectedSubjects")

dataRoot = fullfile("data", "raw", "D1NAMO");
ecgFs = 250;             % ECG sampling frequency [Hz]
segmentLength = 1024;    % ECG samples per segment
lookbackSeconds = 60;    % Use ECG from the minute before each glucose reading

pairs = buildECGPairs(selectedSubjects, dataRoot, lookbackSeconds, segmentLength);

save("ecg_glucose_pairs.mat", "pairs", "ecgFs", "segmentLength", "lookbackSeconds")

fprintf("Total ECG-glucose pairs: %d\n", height(pairs))
bySubset = groupsummary(pairs, "Subset");
bySubset.Percent = 100 * bySubset.GroupCount / height(pairs);
disp(bySubset)