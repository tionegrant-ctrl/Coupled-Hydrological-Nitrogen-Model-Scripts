%% Nitrogen_MassBal.m
% Nitrogen Mass Balance
% Reads monthly hydrology output from HydroBal script
% and observed water quality data, then runs the nitrogen model,
% run_nitrogen_model.m, and exports results for validation.
%
% DEPENDENCIES:
%   run_nitrogen_model.m            — standalone nitrogen model function
%   HydroBal_Output_monthly_*.xlsx  — monthly hydrology output
%   Monthly Water Quailty-Nitrogen.xlsx — observed nitrogen data
%   Nitrogen_calibration_results.mat    — optional calibrated parameters

clc; clear; close all;

%% ---- SECTION 1: Load Hydrology Output ----
[hydroFile, hydroPath] = uigetfile('*.xlsx', 'Select model output Excel file');

if isequal(hydroFile, 0)
    error('No hydrological output file selected. Operation canceled.');
end
hydroFullFile = fullfile(hydroPath, hydroFile);

sheetOptions = {'Aggregated_Output'};
[idxSheet, tfSheet] = listdlg( ...
    'PromptString', 'Select hydrology sheet:', ...
    'SelectionMode', 'single', ...
    'ListString', sheetOptions, ...
    'InitialValue', 1);

if ~tfSheet
    error('No hydrology sheet selected.');
end

hydroData = readtable(hydroFullFile, 'Sheet', sheetOptions{idxSheet}, ...
    'VariableNamingRule', 'preserve');

disp('Hydrology columns found:')
disp(hydroData.Properties.VariableNames)

requiredHydroVars = {'Time','Depth_m','Storage_m3','Rain_m3','Runoff_m3', ...
                     'In1_m3','In2_m3','Out_m3','ET_m3','Seep_m3','Air_Temp'};
for i = 1:numel(requiredHydroVars)
    if ~ismember(requiredHydroVars{i}, hydroData.Properties.VariableNames)
        error('Hydrology file is missing required column: %s', requiredHydroVars{i});
    end
end

if ~isdatetime(hydroData.Time)
    try
        hydroData.Time = datetime(hydroData.Time);
    catch
        hydroData.Time = datetime(hydroData.Time, 'InputFormat', 'MM/dd/yyyy HH:mm');
    end
end

neededHydroForN = {'Time','Storage_m3','In1_m3','In2_m3','Out_m3','Air_Temp'};
hydroData = rmmissing(hydroData, 'DataVariables', neededHydroForN);

if height(hydroData) < 2
    error('Hydrology data must contain at least two rows.');
end

dt_days = days(median(diff(hydroData.Time)));

if dt_days < 0.1
    hydroTT = timetable(hydroData.Time, ...
        hydroData.Depth_m,   hydroData.Storage_m3, ...
        hydroData.Rain_m3,   hydroData.Runoff_m3,  ...
        hydroData.In1_m3,    hydroData.In2_m3,     ...
        hydroData.Out_m3,    hydroData.ET_m3,      ...
        hydroData.Seep_m3,   hydroData.Air_Temp,   ...
        'VariableNames', {'Depth_m','Storage_m3', ...
                          'Rain_m3','Runoff_m3',  ...
                          'In1_m3','In2_m3',       ...
                          'Out_m3','ET_m3',        ...
                          'Seep_m3','Air_Temp'});

    % State variables → monthly mean
    meanTT = retime(hydroTT(:, {'Depth_m','Storage_m3','Air_Temp'}), ...
                    'monthly', 'mean');

    % Volume fluxes → monthly sum
    sumTT  = retime(hydroTT(:, {'Rain_m3','Runoff_m3','In1_m3', ...
                                 'In2_m3','Out_m3','ET_m3','Seep_m3'}), ...
                    'monthly', 'sum');

    hydroMonthlyTT = synchronize(meanTT, sumTT);
    hydroMonthly   = timetable2table(hydroMonthlyTT, 'ConvertRowTimes', true);
    hydroMonthly.Properties.VariableNames{1} = 'Time';
    hydroMonthly.Month = dateshift(hydroMonthly.Time, 'start', 'month');

elseif dt_days > 20 && dt_days < 40
    fprintf('Monthly hydrology detected — using directly.\n');
    hydroData.Month = dateshift(hydroData.Time, 'start', 'month');
    hydroMonthly    = hydroData;

else
    error('Unexpected timestep: %.1f days. Expected hourly (<0.1) or monthly (20–40).', dt_days);
end

%% ---- SECTION 2: Load Observed Nitrogen Data ----
obsFile = 'Monthly Water Quailty-Nitrogen.xlsx';
if ~isfile(obsFile)
    error('Observed Water Quality file not found: %s', obsFile);
end

obsData = readtable(obsFile, 'VariableNamingRule', 'preserve');
obsData.Properties.VariableNames = { ...
    'SamplingMonth','Year','Season','SampleLocation', ...
    'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'};

monthStrings = strcat(string(obsData.SamplingMonth), " 1 ", string(obsData.Year));
obsData.Month = NaT(height(obsData), 1);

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
fprintf('Observation months loaded: %d unique months\n', numel(unique(obsData.Month)));

obsMonthly = groupsummary(obsData, {'Month','SampleLocation'}, 'mean', ...
    {'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'});
obsMonthly.Properties.VariableNames = strrep(obsMonthly.Properties.VariableNames, 'mean_', '');
obsMonthly.SampleLocation = string(obsMonthly.SampleLocation);

Inlet1       = obsMonthly(obsMonthly.SampleLocation == "Inlet 1", :);
Inlet2       = obsMonthly(obsMonthly.SampleLocation == "Inlet 2", :);
Shallow_Pond = obsMonthly(obsMonthly.SampleLocation == "Sp3", :);
Deep_Pond    = obsMonthly(obsMonthly.SampleLocation == "Sp5", :);
Outlet       = obsMonthly(obsMonthly.SampleLocation == "Outlet", :);

pondA = Shallow_Pond(:, {'Month','NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'});
pondB = Deep_Pond(:,    {'Month','NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'});

pondA.Properties.VariableNames(2:end) = strcat("A_", pondA.Properties.VariableNames(2:end));
pondB.Properties.VariableNames(2:end) = strcat("B_", pondB.Properties.VariableNames(2:end));

InPond = outerjoin(pondA, pondB, 'Keys', 'Month', 'MergeKeys', true, 'Type', 'full');

vars = {'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'};
for i = 1:numel(vars)
    a = "A_" + vars{i};
    b = "B_" + vars{i};
    InPond.(vars{i}) = mean([InPond.(a), InPond.(b)], 2, 'omitnan');
end
InPond = InPond(:, [{'Month'}, vars]);

%% ---- SECTION 3: Build Monthly Input Table ----
modelMonths = hydroMonthly(:, {'Month','Depth_m','Storage_m3','Rain_m3', ...
    'Runoff_m3','In1_m3','In2_m3','Out_m3','ET_m3','Seep_m3','Air_Temp'});

modelMonths = outerjoin(modelMonths, Inlet1(:, {'Month','NH4-N','NO3-N','TKN','DON'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
modelMonths.Properties.VariableNames(end-3:end) = {'In1_NH4','In1_NO3','In1_TKN','In1_DON'};

modelMonths = outerjoin(modelMonths, Inlet2(:, {'Month','NH4-N','NO3-N','TKN','DON'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
modelMonths.Properties.VariableNames(end-3:end) = {'In2_NH4','In2_NO3','In2_TKN','In2_DON'};

modelMonths = outerjoin(modelMonths, Outlet(:, {'Month','NH4-N','NO3-N','TKN','DON'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
modelMonths.Properties.VariableNames(end-3:end) = {'Out_NH4_obs','Out_NO3_obs','Out_TKN_obs','Out_DON_obs'};

modelMonths = outerjoin(modelMonths, ...
    InPond(:, {'Month','NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
newNames = {'Pond_NH4','Pond_NO3','Pond_TKN','Pond_DON','Pond_pH','Pond_DO','Pond_TempC','Pond_EC'};
modelMonths.Properties.VariableNames(end-numel(newNames)+1:end) = newNames;
modelMonths = sortrows(modelMonths, 'Month');

modelMonths = outerjoin(modelMonths, ...
    Shallow_Pond(:, {'Month','NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
modelMonths.Properties.VariableNames(end-7:end) = ...
    {'Shallow_NH4','Shallow_NO3','Shallow_TKN','Shallow_DON', ...
     'Shallow_pH','Shallow_DO','Shallow_TempC','Shallow_EC'};

modelMonths = outerjoin(modelMonths, ...
    Deep_Pond(:, {'Month','NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'}), ...
    'Keys','Month','MergeKeys',true,'Type','left');
modelMonths.Properties.VariableNames(end-7:end) = ...
    {'Deep_NH4','Deep_NO3','Deep_TKN','Deep_DON', ...
     'Deep_pH','Deep_DO','Deep_TempC','Deep_EC'};

modelMonths = sortrows(modelMonths, 'Month');

% Derived ON columns
modelMonths.In1_ON = max(modelMonths.In1_TKN - modelMonths.In1_NH4, 0);
modelMonths.In2_ON = max(modelMonths.In2_TKN - modelMonths.In2_NH4, 0);
modelMonths.Pond_ON    = max(modelMonths.Pond_TKN    - modelMonths.Pond_NH4, 0);
modelMonths.Shallow_ON = max(modelMonths.Shallow_TKN - modelMonths.Shallow_NH4, 0);
modelMonths.Deep_ON    = max(modelMonths.Deep_TKN    - modelMonths.Deep_NH4, 0);
modelMonths.Out_ON_obs = max(modelMonths.Out_TKN_obs - modelMonths.Out_NH4_obs, 0);

% Fill gaps in DO
modelMonths.Pond_DO = fillmissing(modelMonths.Pond_DO, 'linear', 'EndValues', 'nearest');

%% ---- SECTION 4: Parameter Loading ----
useCalibratedParams = true;

if useCalibratedParams && isfile('Nitrogen_calibration_results.mat')
    S = load('Nitrogen_calibration_results.mat');
    p = S.results.bestParams;
    disp('Using calibrated nitrogen parameters from Nitrogen_calibration_results.mat')
else
    % Default / manually-entered parameter values
    p.k_min          = 0.0017675;
    p.theta_min      = 1.0583;
    p.k_nit          = 0.0041068;
    p.KDO_nit        = 1.4015;
    p.theta_nit      = 1.0274;
    p.k_den          = 0.46218;
    p.KDO_den        = 0.76216;
    p.theta_den      = 1.0623;
    p.k_upt_nh4      = 0.17116;
    p.k_upt_no3      = 0.49941;
    p.k_set          = 0.058154;
    p.k_DNRA         = 0.57409;
    p.f_upt_ON       = 0.54462;
    p.Ndep_oxi       = 3.4;
    p.Ndep_red       = 5.01;
    disp('Using default nitrogen parameters:')
    disp(p)
end

%% ---- SECTION 5: Run Window Selection ----
% "full"       — run from first available hydrology month
% "validation" — run from a specific start month (edit startMonth would be
%                needed)
runWindow = "full";

switch runWindow
    case "full"
        startMonth = dateshift(hydroMonthly.Time(1), 'start', 'month');
    case "validation"
        startMonth = datetime(2024, 12, 1);   % edit as needed
    otherwise
        error('Unknown runWindow option. Use "full" or "validation".');
end

initIdx = find(modelMonths.Month == startMonth, 1, 'first');
if isempty(initIdx)
    error('No monthly nitrogen data found for the selected start month (%s).', ...
        string(startMonth));
end

modelMonths = modelMonths(initIdx:end, :);
fprintf('Model running from: %s to %s (%d months)\n', ...
    string(modelMonths.Month(1)), string(modelMonths.Month(end)), height(modelMonths));

%% ---- SECTION 6: Pre-run Diagnostics ----
checkVars = {'In1_NH4','In1_NO3','In1_ON', ...
             'In2_NH4','In2_NO3','In2_ON', ...
             'Pond_DO','Air_Temp','Storage_m3', ...
             'In1_m3','In2_m3','Out_m3'};

fprintf('\nMissing value check:\n');
anyMissing = false;
for ii = 1:numel(checkVars)
    nMiss = sum(isnan(modelMonths.(checkVars{ii})));
    if nMiss > 0
        fprintf('  %-18s : %d missing\n', checkVars{ii}, nMiss);
        anyMissing = true;
    end
end

if ~anyMissing
    fprintf('  All forcing variables complete. No missing values.\n');
else
    badRows = false(height(modelMonths), 1);
    for ii = 1:numel(checkVars)
        badRows = badRows | isnan(modelMonths.(checkVars{ii}));
    end
    disp('Rows with missing required values:')
    disp(modelMonths(badRows, [{'Month'}, checkVars]))
    error(['Required forcing data are missing for one or more months. ' ...
           'Review the rows above before running the model.']);
end

%% ---- SECTION 7: Run Nitrogen Model ----
resN = run_nitrogen_model(modelMonths, p);
results = table( ...
    resN.Month(:), ...
    modelMonths.Storage_m3(:), ...
    resN.NH4_mgL(:), ...
    resN.NO3_mgL(:), ...
    resN.ON_mgL(:), ...
    resN.TKN_mgL(:), ...
    resN.DIN_mgL(:), ...
    resN.TN_mgL(:), ...
    'VariableNames', {'Month','Storage_m3', ...
                      'NH4_mgL','NO3_mgL','ON_mgL', ...
                      'TKN_mgL','DIN_mgL','TN_mgL'});

%% ---- SECTION 8: Plots ----
vars      = {'NH4-N',  'NO3-N',  'TKN',  'ON'};
varLabels = {'NH4-N (mg/L)', 'NO3-N (mg/L)', 'TKN (mg/L)', 'ON (mg/L)'};
boxColors = [0.15 0.15 0.15;   % Obs Shallow – near black
             0.65 0.10 0.10;   % Obs Deep    – dark red
             0.10 0.40 0.75];  % Simulated   – blue

% Exclude initial condition row (first month) from metrics and plots
evalIdx = 2:height(modelMonths);

% Derived observed ON
Obs_ON = max(modelMonths.Pond_TKN - modelMonths.Pond_NH4, 0);

% Performance metrics (printed to Command Window)
[R2_NH4, RMSE_NH4, NSE_NH4, Bias_NH4, PBIAS_NH4] = ...
    calc_metrics(modelMonths.Pond_NH4(evalIdx), results.NH4_mgL(evalIdx));
[R2_NO3, RMSE_NO3, NSE_NO3, Bias_NO3, PBIAS_NO3] = ...
    calc_metrics(modelMonths.Pond_NO3(evalIdx), results.NO3_mgL(evalIdx));
[R2_TKN, RMSE_TKN, NSE_TKN, Bias_TKN, PBIAS_TKN] = ...
    calc_metrics(modelMonths.Pond_TKN(evalIdx), results.TKN_mgL(evalIdx));
[R2_ON,  RMSE_ON,  NSE_ON,  Bias_ON,  PBIAS_ON]  = ...
    calc_metrics(Obs_ON(evalIdx), results.ON_mgL(evalIdx));

fprintf('\nModel performance metrics:\n');
fprintf('NH4-N | R^2=%.4f | RMSE=%.4f mg/L | Bias=%.4f | PBIAS=%.2f%% | NSE=%.4f\n', ...
    R2_NH4, RMSE_NH4, Bias_NH4, PBIAS_NH4, NSE_NH4);
fprintf('NO3-N | R^2=%.4f | RMSE=%.4f mg/L | Bias=%.4f | PBIAS=%.2f%% | NSE=%.4f\n', ...
    R2_NO3, RMSE_NO3, Bias_NO3, PBIAS_NO3, NSE_NO3);
fprintf('TKN | R^2=%.4f | RMSE=%.4f mg/L | Bias=%.4f | PBIAS=%.2f%% | NSE=%.4f\n', ...
    R2_TKN, RMSE_TKN, Bias_TKN, PBIAS_TKN, NSE_TKN);
fprintf('ON  | R^2=%.4f | RMSE=%.4f mg/L | Bias=%.4f | PBIAS=%.2f%% | NSE=%.4f\n', ...
    R2_ON,  RMSE_ON,  Bias_ON,  PBIAS_ON,  NSE_ON);

%% -- Plot 1: Box plots — Observed (Shallow / Deep) vs Simulated --
figure('Name','Observed vs Simulated Distributions', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.55 0.75]);
tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

for v = 1:4
    switch vars{v}
        case 'NH4-N'
            shallowVals = modelMonths.Shallow_NH4(evalIdx);
            deepVals    = modelMonths.Deep_NH4(evalIdx);
            simVals     = results.NH4_mgL(evalIdx);
        case 'NO3-N'
            shallowVals = modelMonths.Shallow_NO3(evalIdx);
            deepVals    = modelMonths.Deep_NO3(evalIdx);
            simVals     = results.NO3_mgL(evalIdx);
        case 'TKN'
            shallowVals = modelMonths.Shallow_TKN(evalIdx);
            deepVals    = modelMonths.Deep_TKN(evalIdx);
            simVals     = results.TKN_mgL(evalIdx);
        case 'ON'
            shallowVals = modelMonths.Shallow_ON(evalIdx);
            deepVals    = modelMonths.Deep_ON(evalIdx);
            simVals     = results.ON_mgL(evalIdx);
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
    title(vars{v}, 'FontSize', 11, 'FontWeight','bold');
    grid on;
    set(gca,'FontSize',10);
end

sgtitle('Observed (Shallow / Deep) vs Simulated Distributions', ...
    'FontSize', 13, 'FontWeight','bold');

%% -- Plot 2: Scatter plots — Observed vs Simulated --
obsData  = {modelMonths.Pond_NH4(evalIdx), modelMonths.Pond_NO3(evalIdx), ...
            modelMonths.Pond_TKN(evalIdx), Obs_ON(evalIdx)};
simData  = {results.NH4_mgL(evalIdx), results.NO3_mgL(evalIdx), ...
            results.TKN_mgL(evalIdx), results.ON_mgL(evalIdx)};
R2list   = [R2_NH4,   R2_NO3,   R2_TKN,   R2_ON];
RMSElist = [RMSE_NH4, RMSE_NO3, RMSE_TKN, RMSE_ON];
PBlist   = [PBIAS_NH4,PBIAS_NO3,PBIAS_TKN,PBIAS_ON];

figure('Name','Scatter Plots – Observed vs Simulated', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.55 0.75]);
tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

for v = 1:4
    obs  = obsData{v};
    sim  = simData{v};
    good = ~isnan(obs) & ~isnan(sim);
    obs  = obs(good);
    sim  = sim(good);

    nexttile
    scatter(obs, sim, 45, [0.10 0.40 0.75], 'filled');
    hold on;
    axLim = [min([obs; sim]), max([obs; sim])];
    if diff(axLim) == 0, axLim = axLim + [-0.1, 0.1]; end
    plot(axLim, axLim, 'k--', 'LineWidth', 1.2);
    hold off;
    xlabel(['Observed ' varLabels{v}]);
    ylabel(['Simulated ' varLabels{v}]);
    title(sprintf('%s | R²=%.3f  RMSE=%.3f  PBIAS=%.1f%%', ...
        vars{v}, R2list(v), RMSElist(v), PBlist(v)), 'FontSize', 9);
    axis equal;
    xlim(axLim); ylim(axLim);
    grid on;
    set(gca,'FontSize',9);
end

sgtitle('Observed vs Simulated – Scatter Plots', ...
    'FontSize', 13, 'FontWeight','bold');
%% -- Plot 3: Time-series — Observed Shallow / Deep vs Simulated --
simTS   = {results.NH4_mgL,  results.NO3_mgL,  results.TKN_mgL,  results.ON_mgL};
shallow = {'Shallow_NH4',    'Shallow_NO3',    'Shallow_TKN',    'Shallow_ON'};
deep    = {'Deep_NH4',       'Deep_NO3',       'Deep_TKN',       'Deep_ON'};

figure('Name','Time Series – Observed vs Simulated', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.80 0.65]);
tl = tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

legendHandles = gobjects(4, 1);   % holds one set of handles for the shared legend

for v = 1:4
    shallowVals = modelMonths.(shallow{v});
    deepVals    = modelMonths.(deep{v});
    simVals     = simTS{v};
    monthTimes  = modelMonths.Month;

    envLow   = min([shallowVals, deepVals], [], 2, 'omitnan');
    envHigh  = max([shallowVals, deepVals], [], 2, 'omitnan');
    validEnv = ~(isnan(envLow) | isnan(envHigh));

    nexttile;

    % Shaded envelope
    h_fill = fill([monthTimes(validEnv); flipud(monthTimes(validEnv))], ...
                  [envLow(validEnv);     flipud(envHigh(validEnv))], ...
                  [0.88 0.88 0.88], 'EdgeColor','none', 'FaceAlpha',0.6);
    hold on;

    % Envelope boundary dashes
    plot(monthTimes, envLow,  'k--', 'LineWidth', 0.8);
    plot(monthTimes, envHigh, 'k--', 'LineWidth', 0.8);

    % Simulated — blue line + circles
    h_sim = plot(monthTimes, simVals, '-o', ...
        'Color',           [0.10 0.40 0.75], ...
        'LineWidth',        1.8, ...
        'MarkerSize',       6, ...
        'MarkerFaceColor', [0.10 0.40 0.75]);

    % Observed shallow — black squares
    h_sh = plot(monthTimes, shallowVals, 's', ...
        'Color',           [0.15 0.15 0.15], ...
        'MarkerSize',       7, ...
        'MarkerFaceColor', [0.15 0.15 0.15], ...
        'LineStyle',       'none');

    % Observed deep — dark red triangles
    h_dp = plot(monthTimes, deepVals, '^', ...
        'Color',           [0.65 0.10 0.10], ...
        'MarkerSize',       7, ...
        'MarkerFaceColor', [0.65 0.10 0.10], ...
        'LineStyle',       'none');

    hold off;
    ylabel(varLabels{v});
    title(vars{v}, 'FontSize', 11, 'FontWeight','bold');
    grid on;
    set(gca,'FontSize',10);
    xtickangle(30);

    % Capture handles from first tile only
    if v == 1
        legendHandles = [h_sim, h_sh, h_dp, h_fill];
    end
end

% Title on the tiled layout — renders at top correctly
title(tl, 'Modeled Whole Pond vs Shallow/Deep Observations – Time Series', ...
    'FontSize', 13, 'FontWeight','bold');

% Shared legend in a dedicated south tile — no dummy axis needed
lgd = legend(legendHandles, ...
    {'Simulated', 'Obs Shallow (Sp3)', 'Obs Deep (Sp5)', 'Obs Envelope'}, ...
    'Orientation','horizontal', 'FontSize', 10);
lgd.Layout.Tile = 'south';
%% Plot 4: Annual Nitrogen Balance Summary
N_inflow = sum(resN.Lin_NH4_kg + resN.Lin_NO3_kg + resN.Lin_ON_kg, 'omitnan');
N_dep    = sum(resN.Ldep_NH4_kg + resN.Ldep_NO3_kg, 'omitnan');
N_export = sum(resN.Lout_NH4_kg + resN.Lout_NO3_kg + resN.Lout_ON_kg, 'omitnan');
N_denit  = sum(resN.Rden_kg, 'omitnan');
N_settle = sum(resN.Rsettle_kg, 'omitnan');
N_uptake = sum((1 - p.f_upt_ON) * (resN.RuptNH4_kg + resN.RuptNO3_kg), 'omitnan');

TotalIn   = N_inflow + N_dep;
TotalOut  = N_export + N_denit + N_settle + N_uptake;
NetStore  = TotalIn - TotalOut;
ExportPct = 100 * N_export / TotalIn;
RetainPct = 100 * (TotalIn - N_export) / TotalIn;

values = [ N_inflow, N_dep, -N_export, -N_denit, -N_settle, -N_uptake ];
labels = {'Inflow','Atm. Deposition','Export','Denitrification','Settling','Plant Uptake'};
colors = [0.11 0.62 0.46;   % Inflow         - teal
          0.22 0.54 0.87;   % Deposition     - blue
          0.89 0.29 0.29;   % Export         - RED (highlight)
          0.50 0.47 0.87;   % Denitrification- purple
          0.73 0.46 0.09;   % Settling       - amber
          0.39 0.60 0.13];  % Plant uptake   - green

fig = figure('Name','Nitrogen Balance Summary','Color','w','Position',[100 100 950 540]);
ax  = axes(fig); hold(ax,'on');
for i = 1:numel(values)
    if i == 3
        bar(ax, i, values(i), 0.65, 'FaceColor', colors(i,:), 'EdgeColor','k', 'LineWidth',1.5);
    else
        bar(ax, i, values(i), 0.65, 'FaceColor', colors(i,:), 'EdgeColor','none');
    end
    ypos = values(i) + sign(values(i))*max(abs(values))*0.02;
    text(ax, i, ypos, sprintf('%.0f kg', abs(values(i))), ...
        'HorizontalAlignment','center','FontSize',9,'FontWeight','bold');
end
yline(ax, 0, 'k-', 'LineWidth', 0.8);
yline(ax,  TotalIn,  '--','Color',[0.2 0.5 0.8],'LineWidth',1.2, ...
    'Label',sprintf('Total In: %.0f kg', TotalIn), 'LabelHorizontalAlignment','left');
yline(ax, -TotalOut, '--','Color',[0.8 0.2 0.2],'LineWidth',1.2, ...
    'Label',sprintf('Total Out: %.0f kg', TotalOut),'LabelHorizontalAlignment','left');
text(ax, numel(values)+0.55, -N_export, sprintf('Export = %.0f%% of input', ExportPct), ...
    'Color',[0.85 0.2 0.2],'FontWeight','bold','FontSize',10);
text(ax, numel(values)+0.55, NetStore, sprintf('Net \\DeltaStorage\n%.0f kg', NetStore), ...
    'Color',[0.3 0.3 0.3],'FontSize',9);
set(ax,'XTick',1:numel(labels),'XTickLabel',labels,'FontSize',12,'Box','off');
ylabel(ax,'Nitrogen load (kg N / yr)','FontSize',14,'FontWeight','bold');
title(ax, sprintf('Annual Nitrogen Balance | %s to %s', ...
    char(modelMonths.Month(1),'MM/dd/yyyy'), char(modelMonths.Month(end),'MM/dd/yyyy')));
grid(ax,'on'); hold(ax,'off');

% Closure check (clamping + denit scaling can leave a small residual)
Nmass = @(r,i) (resN.NH4_mgL(i)+resN.NO3_mgL(i)+resN.ON_mgL(i))*modelMonths.Storage_m3(i)/1e3;
fprintf('Flux net = %.0f kg | State change = %.0f kg | residual = %.1f kg\n', ...
    NetStore, Nmass(resN,height(modelMonths))-Nmass(resN,1), ...
    NetStore-(Nmass(resN,height(modelMonths))-Nmass(resN,1)));
%% ---- SECTION 10: Export ----
timestampStr = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outFile = ['NitrogenBoxModel_Output_' timestampStr '.xlsx'];

writetable(results,       outFile, 'Sheet', 'Modeled_N');
writetable(modelMonths,   outFile, 'Sheet', 'Model_Inputs');


fprintf('\nNitrogen model results saved to: %s\n', outFile);

%% ---- LOCAL FUNCTION ----
function [R2, RMSE, NSE, Bias, PBIAS] = calc_metrics(obs, sim)
    obs = obs(:);   sim = sim(:);
    good = ~(isnan(obs) | isnan(sim));
    obs = obs(good);   sim = sim(good);

    if numel(obs) < 3
        R2 = NaN; RMSE = NaN; NSE = NaN; Bias = NaN; PBIAS = NaN;
        return
    end

    RMSE = sqrt(mean((sim - obs).^2));

    cc = corrcoef(obs, sim);
    R2 = NaN;
    if all(size(cc) == [2 2]), R2 = cc(1,2)^2; end

    denom = sum((obs - mean(obs)).^2);
    if denom > 0
        NSE = 1 - sum((obs - sim).^2) / denom;
    else
        NSE = NaN;
    end

    Bias  = mean(sim - obs);
    PBIAS = 100 * sum(sim - obs) / sum(obs);
end