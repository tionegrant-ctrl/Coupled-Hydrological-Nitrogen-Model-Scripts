clc; clear; close all;
%% Select modeled nitrogen output file
[modelFile, modelPath] = uigetfile('*.xlsx', 'Select nitrogen model output Excel file');

if isequal(modelFile,0)
    error('No modeled nitrogen output file selected. Operation canceled.');
end

modelFullFile = fullfile(modelPath, modelFile);

%% Selection of Sheet for Validation
sheetOptions = {'Modeled_N'};
[idxSheet, tfSheet] = listdlg( ...
    'PromptString', 'Select modeled output sheet to validate:', ...
    'SelectionMode', 'single', ...
    'ListString', sheetOptions, ...
    'InitialValue', 1);

if ~tfSheet
    error('No modeled output sheet selected.');
end

modelSheet = sheetOptions{idxSheet};

%% Load modeled nitrogen data
modelData = readtable(modelFullFile, 'Sheet', modelSheet, 'VariableNamingRule', 'preserve');

disp('Modeled nitrogen data columns found:')
disp(modelData.Properties.VariableNames)

requiredModelVars = {'Month','NH4_mgL','NO3_mgL','TKN_mgL','ON_mgL'};
for i = 1:numel(requiredModelVars)
    if ~ismember(requiredModelVars{i}, modelData.Properties.VariableNames)
        error('Modeled output file is missing required column: %s', requiredModelVars{i});
    end
end

if ~isdatetime(modelData.Month)
    try
        modelData.Month = datetime(modelData.Month);
    catch
        error('Could not parse modeled Month column as datetime.');
    end
end

modelData = modelData(:, {'Month','NH4_mgL','NO3_mgL','TKN_mgL','ON_mgL'});

%% Load observed water-quality data
obsFile = 'Monthly Water Quailty-Nitrogen.xlsx';

if ~isfile(obsFile)
    error('Observed file Monthly Water Quailty-Nitrogen.xlsx not found.');
end

obsData = readtable(obsFile, 'VariableNamingRule', 'preserve');

disp('Observed nitrogen data columns found:')
disp(obsData.Properties.VariableNames)

% Standardize names
obsData.Properties.VariableNames = { ...
    'SamplingMonth','Year','Season','SampleLocation', ...
    'NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'};

% Robust mixed month parsing
monthStrings = strcat(string(obsData.SamplingMonth), " 1 ", string(obsData.Year));
obsData.Month = NaT(height(obsData),1);

for ii = 1:height(obsData)
    try
        obsData.Month(ii) = datetime(monthStrings(ii), 'InputFormat', 'MMMM d yyyy', 'Locale', 'en_US');
    catch
        obsData.Month(ii) = datetime(monthStrings(ii), 'InputFormat', 'MMM d yyyy', 'Locale', 'en_US');
    end
end

if any(isnat(obsData.Month))
    disp(obsData(isnat(obsData.Month), {'SamplingMonth','Year','SampleLocation'}))
    error('Some observation months could not be parsed.');
end

obsData = sortrows(obsData, {'Month','SampleLocation'});

%% Aggregate observed data to monthly by station
obsMonthly = groupsummary(obsData, {'Month','SampleLocation'}, 'mean', ...
    {'NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'});

obsMonthly.Properties.VariableNames = strrep(obsMonthly.Properties.VariableNames, 'mean_', '');
obsMonthly.SampleLocation = string(obsMonthly.SampleLocation);

%% Build observed pond average and shallow/deep envelope 
Shallow_Pond = obsMonthly(obsMonthly.SampleLocation == "Sp3", :);
Deep_Pond    = obsMonthly(obsMonthly.SampleLocation == "Sp5", :);

ShallowObs = Shallow_Pond(:, {'Month','NH4N','NO3N','TKN','DON'});
DeepObs    = Deep_Pond(:,    {'Month','NH4N','NO3N','TKN','DON'});

ShallowObs.Properties.VariableNames(2:end) = ...
    {'Shallow_NH4','Shallow_NO3','Shallow_TKN','Shallow_DON'};

DeepObs.Properties.VariableNames(2:end) = ...
    {'Deep_NH4','Deep_NO3','Deep_TKN','Deep_DON'};

InPond = outerjoin(ShallowObs, DeepObs, ...
    'Keys','Month','MergeKeys',true,'Type','full');

InPond.Obs_NH4 = mean([InPond.Shallow_NH4, InPond.Deep_NH4], 2, 'omitnan');
InPond.Obs_NO3 = mean([InPond.Shallow_NO3, InPond.Deep_NO3], 2, 'omitnan');
InPond.Obs_TKN = mean([InPond.Shallow_TKN, InPond.Deep_TKN], 2, 'omitnan');

InPond.Shallow_ON = InPond.Shallow_TKN - InPond.Shallow_NH4;
InPond.Shallow_ON(InPond.Shallow_ON < 0) = 0;

InPond.Deep_ON = InPond.Deep_TKN - InPond.Deep_NH4;
InPond.Deep_ON(InPond.Deep_ON < 0) = 0;

InPond.Obs_ON = InPond.Obs_TKN - InPond.Obs_NH4;
InPond.Obs_ON(InPond.Obs_ON < 0) = 0;

%% Align modeled and observed data
modelTT = timetable(modelData.Month, modelData.NH4_mgL, modelData.NO3_mgL, ...
    modelData.TKN_mgL, modelData.ON_mgL, ...
    'VariableNames', {'Sim_NH4','Sim_NO3','Sim_TKN','Sim_ON'});

obsTT = timetable(InPond.Month, ...
    InPond.Obs_NH4, InPond.Obs_NO3, InPond.Obs_TKN, InPond.Obs_ON, ...
    InPond.Shallow_NH4, InPond.Deep_NH4, ...
    InPond.Shallow_NO3, InPond.Deep_NO3, ...
    InPond.Shallow_TKN, InPond.Deep_TKN, ...
    InPond.Shallow_ON,  InPond.Deep_ON, ...
    'VariableNames', {'Obs_NH4','Obs_NO3','Obs_TKN','Obs_ON', ...
                      'Shallow_NH4','Deep_NH4', ...
                      'Shallow_NO3','Deep_NO3', ...
                      'Shallow_TKN','Deep_TKN', ...
                      'Shallow_ON','Deep_ON'});
combinedTT = synchronize(modelTT, obsTT, 'intersection');

if isempty(combinedTT)
    error('No overlapping timestamps found between modeled and observed nitrogen data.');
end

%% Remove rows with missing values separately by variable
validNH4 = ~isnan(combinedTT.Sim_NH4) & ~isnan(combinedTT.Obs_NH4);
NH4_TT = combinedTT(validNH4, {'Sim_NH4','Obs_NH4'});

validNO3 = ~isnan(combinedTT.Sim_NO3) & ~isnan(combinedTT.Obs_NO3);
NO3_TT = combinedTT(validNO3, {'Sim_NO3','Obs_NO3'});

validTKN = ~isnan(combinedTT.Sim_TKN) & ~isnan(combinedTT.Obs_TKN);
TKN_TT = combinedTT(validTKN, {'Sim_TKN','Obs_TKN'});

validON = ~isnan(combinedTT.Sim_ON) & ~isnan(combinedTT.Obs_ON);
ON_TT = combinedTT(validON, {'Sim_ON','Obs_ON'});
%% Metrics
[NH4_R2, NH4_RMSE, NH4_NSE ,NH4_Bias, NH4_PBIAS] = calc_metrics(NH4_TT.Obs_NH4, NH4_TT.Sim_NH4);
[NO3_R2, NO3_RMSE, NO3_NSE, NO3_Bias, NO3_PBIAS] = calc_metrics(NO3_TT.Obs_NO3, NO3_TT.Sim_NO3);
[TKN_R2, TKN_RMSE, TKN_NSE, TKN_Bias, TKN_PBIAS] = calc_metrics(TKN_TT.Obs_TKN, TKN_TT.Sim_TKN);
[ON_R2, ON_RMSE, ON_NSE, ON_Bias, ON_PBIAS]   = calc_metrics(ON_TT.Obs_ON, ON_TT.Sim_ON);
%% ENVELOPE DIAGNOSTICS 

[inside_NH4, fracInside_NH4] = calc_envelope_fraction( ...
    combinedTT.Sim_NH4, combinedTT.Shallow_NH4, combinedTT.Deep_NH4);

[inside_NO3, fracInside_NO3] = calc_envelope_fraction( ...
    combinedTT.Sim_NO3, combinedTT.Shallow_NO3, combinedTT.Deep_NO3);

[inside_TKN, fracInside_TKN] = calc_envelope_fraction( ...
    combinedTT.Sim_TKN, combinedTT.Shallow_TKN, combinedTT.Deep_TKN);

[inside_ON, fracInside_ON] = calc_envelope_fraction( ...
    combinedTT.Sim_ON, combinedTT.Shallow_ON, combinedTT.Deep_ON);

fprintf('\nWithin shallow-deep envelope diagnostics:\n');
fprintf('NH4  within envelope: %.1f%% of matched months\n', fracInside_NH4);
fprintf('NO3  within envelope: %.1f%% of matched months\n', fracInside_NO3);
fprintf('TKN  within envelope: %.1f%% of matched months\n', fracInside_TKN);
fprintf('ON   within envelope: %.1f%% of matched months\n', fracInside_ON);

envelopeTable = table( ...
    combinedTT.Time, ...
    combinedTT.Shallow_NH4, combinedTT.Deep_NH4, combinedTT.Sim_NH4, inside_NH4, ...
    combinedTT.Shallow_NO3, combinedTT.Deep_NO3, combinedTT.Sim_NO3, inside_NO3, ...
    combinedTT.Shallow_TKN, combinedTT.Deep_TKN, combinedTT.Sim_TKN, inside_TKN, ...
    combinedTT.Shallow_ON,  combinedTT.Deep_ON,  combinedTT.Sim_ON,  inside_ON, ...
    'VariableNames', { ...
    'Month', ...
    'Shallow_NH4','Deep_NH4','Sim_NH4','Inside_NH4', ...
    'Shallow_NO3','Deep_NO3','Sim_NO3','Inside_NO3', ...
    'Shallow_TKN','Deep_TKN','Sim_TKN','Inside_TKN', ...
    'Shallow_ON','Deep_ON','Sim_ON','Inside_ON'});
%% Display results
fprintf('\nNitrogen Validation Results\n');
fprintf('---------------------------\n');
fprintf('Modeled sheet: %s\n', modelSheet);
fprintf('Matched NH4 points: %d\n', height(NH4_TT));
fprintf('Matched NO3 points: %d\n', height(NO3_TT));
fprintf('Matched TKN points: %d\n', height(TKN_TT));
fprintf('Matched ON points:  %d\n', height(ON_TT));

fprintf('\nNH4  | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    NH4_R2, NH4_RMSE, NH4_Bias, NH4_PBIAS, NH4_NSE);
fprintf('\nNO3  | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    NO3_R2, NO3_RMSE, NO3_Bias, NO3_PBIAS, NO3_NSE);
fprintf('\nTKN  | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    TKN_R2, TKN_RMSE, TKN_Bias, TKN_PBIAS, TKN_NSE);
fprintf('\nON  | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    ON_R2, ON_RMSE, ON_Bias, ON_PBIAS, ON_NSE);
%% --- BOX PLOTS: All four variables in one figure ---

vars      = {'NH4',  'NO3',  'TKN',  'ON'};
varLabels = {'NH4-N (mg/L)', 'NO3-N (mg/L)', 'TKN (mg/L)', 'ON (mg/L)'};
boxColors = [0.15 0.15 0.15;
             0.65 0.10 0.10;
             0.10 0.40 0.75];

figure('Name','Validation – Box Plots', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.55 0.75]);
tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

for v = 1:4
    switch vars{v}
        case 'NH4'
            shallowVals = combinedTT.Shallow_NH4;
            deepVals    = combinedTT.Deep_NH4;
            simVals     = combinedTT.Sim_NH4;
        case 'NO3'
            shallowVals = combinedTT.Shallow_NO3;
            deepVals    = combinedTT.Deep_NO3;
            simVals     = combinedTT.Sim_NO3;
        case 'TKN'
            shallowVals = combinedTT.Shallow_TKN;
            deepVals    = combinedTT.Deep_TKN;
            simVals     = combinedTT.Sim_TKN;
        case 'ON'
            shallowVals = combinedTT.Shallow_ON;
            deepVals    = combinedTT.Deep_ON;
            simVals     = combinedTT.Sim_ON;
    end

    allVals     = [shallowVals; deepVals; simVals];
    groupLabels = [repmat({'Obs Shallow'}, numel(shallowVals), 1);
                   repmat({'Obs Deep'},    numel(deepVals),    1);
                   repmat({'Simulated'},   numel(simVals),     1)];

    nexttile
    boxplot(allVals, groupLabels, ...
        'Colors',  boxColors, ...
        'Symbol',  'k+', ...
        'Widths',  0.45, ...
        'Whisker', 1.5);
    set(findobj(gca,'Tag','Median'), 'LineWidth', 2);
    ylabel(varLabels{v});
    title(vars{v}, 'FontSize', 11, 'FontWeight', 'bold');
    grid on;
    set(gca, 'FontSize', 10);
end

sgtitle('Validation: Observed (Shallow / Deep) vs Simulated Distributions', ...
    'FontSize', 13, 'FontWeight', 'bold');

%% --- SCATTER PLOTS: All four variables in one figure ---

obsList  = {NH4_TT.Obs_NH4, NO3_TT.Obs_NO3, TKN_TT.Obs_TKN, ON_TT.Obs_ON};
simList  = {NH4_TT.Sim_NH4, NO3_TT.Sim_NO3, TKN_TT.Sim_TKN, ON_TT.Sim_ON};
R2list   = [NH4_R2,    NO3_R2,    TKN_R2,    ON_R2];
RMSElist = [NH4_RMSE,  NO3_RMSE,  TKN_RMSE,  ON_RMSE];
PBlist   = [NH4_PBIAS, NO3_PBIAS, TKN_PBIAS, ON_PBIAS];

figure('Name','Validation – Scatter Plots', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.55 0.75]);
tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

for v = 1:4
    obs = obsList{v};
    sim = simList{v};

    good = ~isnan(obs) & ~isnan(sim);
    obs  = obs(good);
    sim  = sim(good);

    nexttile
    scatter(obs, sim, 45, [0.10 0.40 0.75], 'filled');
    hold on;
    axLim = [min([obs; sim]), max([obs; sim])];
    plot(axLim, axLim, 'k--', 'LineWidth', 1.2);
    hold off;
    xlabel(['Observed ' varLabels{v}]);
    ylabel(['Simulated ' varLabels{v}]);
    title(sprintf('%s | R² = %.3f  RMSE = %.3f  PBIAS = %.1f%%', ...
        vars{v}, R2list(v), RMSElist(v), PBlist(v)), 'FontSize', 9);
    axis equal;
    xlim(axLim); ylim(axLim);
    grid on;
    set(gca, 'FontSize', 9);
end

sgtitle('Validation: Observed vs Simulated – Scatter Plots', ...
    'FontSize', 13, 'FontWeight', 'bold');

%% Save validation results
timestampStr = char(datetime('now','Format','yyyyMMdd_HHmmss'));
validationFile = ['Nitrogen_Validation_' timestampStr '.xlsx'];

metricsTable = table( ...
    ["NH4";"NO3";"TKN";"ON"], ...
    [NH4_R2; NO3_R2; TKN_R2; ON_R2], ...
    [NH4_RMSE; NO3_RMSE; TKN_RMSE; ON_RMSE], ...
    [NH4_Bias; NO3_Bias; TKN_Bias; ON_Bias], ...
    [NH4_PBIAS; NO3_PBIAS; TKN_PBIAS; ON_PBIAS], ...
    [NH4_NSE; NO3_NSE; TKN_NSE; ON_NSE], ...
    [fracInside_NH4; fracInside_NO3; fracInside_TKN; fracInside_ON], ...
    [height(NH4_TT); height(NO3_TT); height(TKN_TT); height(ON_TT)], ...
    'VariableNames', {'Variable','R2','RMSE_mgL','Bias_mgL','PBIAS_pct','NSE','WithinEnvelope_pct','MatchedPoints'});

comparisonTable = timetable2table(combinedTT, 'ConvertRowTimes', true);
comparisonTable.Properties.VariableNames{1} = 'Month';

writetable(metricsTable, validationFile, 'Sheet', 'Metrics');
writetable(comparisonTable, validationFile, 'Sheet', 'Comparison');
writetable(envelopeTable, validationFile, 'Sheet', 'Envelope_Diagnostics');

fprintf('\nNitrogen validation results saved to: %s\n', validationFile);

%% ---------- Local functions ----------
function [R2, RMSE, NSE, Bias, PBIAS] = calc_metrics(obs, sim)

obs = obs(:);
sim = sim(:);

valid = ~(isnan(obs) | isnan(sim));
obs = obs(valid);
sim = sim(valid);

if numel(obs) < 2
    R2 = NaN; RMSE = NaN; NSE = NaN; Bias = NaN; PBIAS = NaN;
    return
end

if std(obs) == 0 || std(sim) == 0
    R2 = NaN;
else
    R = corrcoef(obs, sim);
    R2 = R(1,2)^2;
end

RMSE = sqrt(mean((sim - obs).^2));

if sum((obs - mean(obs)).^2) == 0
    NSE = NaN;
else
    NSE = 1 - sum((obs - sim).^2) / sum((obs - mean(obs)).^2);
end

Bias = mean(sim - obs);
if sum(obs) ~= 0
    PBIAS = 100 * sum(sim - obs) / sum(obs);
else
    PBIAS = NaN;
end
end
function [inside, fracInside] = calc_envelope_fraction(sim, shallowObs, deepObs)

sim = sim(:);
shallowObs = shallowObs(:);
deepObs = deepObs(:);

obsLow = min([shallowObs, deepObs], [], 2, 'omitnan');
obsHigh = max([shallowObs, deepObs], [], 2, 'omitnan');

valid = ~(isnan(sim) | isnan(obsLow) | isnan(obsHigh));

inside = false(size(sim));
inside(valid) = sim(valid) >= obsLow(valid) & sim(valid) <= obsHigh(valid);

if any(valid)
    fracInside = mean(inside(valid)) * 100;
else
    fracInside = NaN;
end

end