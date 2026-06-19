% Hydro_Validation.m
%% Select modeled output file
[modelFile, modelPath] = uigetfile('*.xlsx', 'Select model output Excel file');

if isequal(modelFile,0)
    error('No modeled output file selected. Operation canceled.');
end

modelFullFile = fullfile(modelPath, modelFile);

sheetOptions = {'Raw_Output','Aggregated_Output'};
[idxSheet, tfSheet] = listdlg( ...
    'PromptString', 'Select modeled output sheet to validate:', ...
    'SelectionMode', 'single', ...
    'ListString', sheetOptions, ...
    'InitialValue', 1);

if ~tfSheet
    error('No modeled output sheet selected.');
end

modelSheet = sheetOptions{idxSheet};
modelData = readtable(modelFullFile, 'Sheet', modelSheet, 'VariableNamingRule', 'preserve');

disp('Modeled data columns found:')
disp(modelData.Properties.VariableNames)

requiredModelVars = {'Time','Depth_m'};
for i = 1:numel(requiredModelVars)
    if ~ismember(requiredModelVars{i}, modelData.Properties.VariableNames)
        error('Modeled output file is missing required column: %s', requiredModelVars{i});
    end
end

if ~isdatetime(modelData.Time)
    try
        modelData.Time = datetime(modelData.Time);
    catch
        modelData.Time = datetime(modelData.Time, 'InputFormat', 'MM/dd/yyyy HH:mm');
    end
end

% Convert modeled depth to elevation [ft]
modelData.ModelElevation_ft = 22.7 + modelData.Depth_m * 3.281;

% Keep only needed columns
modelData = modelData(:, {'Time','ModelElevation_ft'});

if height(modelData) < 2
    error('Modeled data must contain at least two rows.');
end

dt_hours = hours(median(diff(modelData.Time)));

if dt_hours < 2
    modelInterval = 'hourly';
elseif dt_hours < 36
    modelInterval = 'daily';
elseif dt_hours < 24*10
    modelInterval = 'weekly';
else
    modelInterval = 'monthly';
end

fprintf('Detected modeled interval: %s\n', modelInterval);

%% Load observed pond elevation data
obsFile = 'Countywaterlevel.xlsx';

if ~isfile(obsFile)
    error('Observed data file Countywaterlevel.xlsx not found.');
end

obsData = readtable(obsFile, ...
    'Sheet', 'Waterlevel', ...
    'Range', 'A:B', ...
    'VariableNamingRule', 'preserve');

disp('Observed data columns found:')
disp(obsData.Properties.VariableNames)

obsData.Properties.VariableNames = {'Time','Elevation'};

if ~isdatetime(obsData.Time)
    try
        obsData.Time = datetime(obsData.Time);
    catch
        obsData.Time = datetime(obsData.Time, 'InputFormat', 'MM/dd/yyyy HH:mm');
    end
end

obsData = rmmissing(obsData, 'DataVariables', {'Time','Elevation'});

%% Limit observed data to its stated range if needed
obsStart = datetime('08/30/2023 00:00', 'InputFormat', 'MM/dd/yyyy HH:mm');
obsEnd   = datetime('10/25/2024 15:15', 'InputFormat', 'MM/dd/yyyy HH:mm');

obsData = obsData(obsData.Time >= obsStart & obsData.Time <= obsEnd, :);

if isempty(obsData)
    error('Observed dataset is empty after date filtering.');
end

%% Create timetables
modelTT = timetable(modelData.Time, modelData.ModelElevation_ft, ...
    'VariableNames', {'ModeledElevation_ft'});

obsTT_raw = timetable(obsData.Time, obsData.Elevation, ...
    'VariableNames', {'ObservedElevation_ft'});

%% Aggregate observed data to match model interval
switch lower(modelInterval)
    case 'hourly'
        obsTT = retime(obsTT_raw, 'hourly', 'mean');
    case 'daily'
        obsTT = retime(obsTT_raw, 'daily', 'mean');
    case 'weekly'
        obsTT = retime(obsTT_raw, 'weekly', 'mean');
    case 'monthly'
        obsTT = retime(obsTT_raw, 'monthly', 'mean');
    otherwise
        obsTT = obsTT_raw;
end

%% Align timestamps
combinedTT = synchronize(modelTT, obsTT, 'intersection');

if isempty(combinedTT)
    error('No overlapping timestamps found between model output and processed observed data.');
end

% Remove missing values
validIdx = ~isnan(combinedTT.ModeledElevation_ft) & ~isnan(combinedTT.ObservedElevation_ft);
combinedTT = combinedTT(validIdx,:);

if height(combinedTT) < 2
    error('Not enough overlapping valid data points for validation.');
end

%% Extract aligned vectors
model = combinedTT.ModeledElevation_ft;
obs   = combinedTT.ObservedElevation_ft;

%% Performance metrics
R = corrcoef(obs, model);
R2 = R(1,2)^2;

RMSE = sqrt(mean((model - obs).^2));

NSE = 1 - sum((obs - model).^2) / sum((obs - mean(obs)).^2);

%% Display results
fprintf('\nModel Validation Results\n');
fprintf('------------------------\n');
fprintf('Modeled sheet: %s\n', modelSheet);
fprintf('Detected interval: %s\n', modelInterval);
fprintf('Number of matched points: %d\n', numel(obs));
fprintf('R^2  = %.4f\n', R2);
fprintf('RMSE = %.4f ft\n', RMSE);
fprintf('NSE  = %.4f\n', NSE);

%% Time series plot
% Convert elevations from ft to meters for plotting
modelElev_m = combinedTT.ModeledElevation_ft / 3.281;
obsElev_m   = combinedTT.ObservedElevation_ft / 3.281;
crestElev_m = 8.55;

figure('Name','Observed vs Modeled Elevation','Color','w');
ax = axes;
hold(ax,'on');

% --- Seasonal shading ---
tVec     = combinedTT.Time;          
yr_start = year(tVec(1));
yr_end   = year(tVec(end));

yPad  = 0.1;
yLow  = min([modelElev_m; obsElev_m]) - yPad;   
yHigh = max([modelElev_m; obsElev_m]) + yPad;  

for yr = yr_start : yr_end

    % Wet season: May 1 – Oct 31 of this year
    wetStart = max(datetime(yr,  5,  1),              tVec(1));
    wetEnd   = min(datetime(yr, 10, 31, 23, 59, 0),   tVec(end));

    % Dry season block 1: Nov 1 (prior year) – Apr 30 (this year)
    dry1Start = max(datetime(yr-1, 11,  1),            tVec(1));
    dry1End   = min(datetime(yr,    4, 30, 23, 59, 0), tVec(end));

    % Dry season block 2: Nov 1 (this year) – Apr 30 (next year)
    dry2Start = max(datetime(yr,   11,  1),            tVec(1));
    dry2End   = min(datetime(yr+1,  4, 30, 23, 59, 0), tVec(end));

    if wetStart < wetEnd
        patch(ax,[wetStart wetEnd wetEnd wetStart], ...
            [yLow yLow yHigh yHigh], ...
            [0.68 0.85 0.90], ...
            'EdgeColor', 'none','FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry1Start < dry1End
        patch(ax, ...               
            [dry1Start dry1End dry1End dry1Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry2Start < dry2End
        patch(ax, ...                
            [dry2Start dry2End dry2End dry2Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end
end

% --- Elevation lines ---
plot(ax, tVec, obsElev_m,   'k',  'LineWidth', 1.5, 'DisplayName', 'Observed');
plot(ax, tVec, modelElev_m, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Modeled');

% --- Outflow crest reference ---
yline(ax, crestElev_m, 'r--', 'LineWidth', 1.4, ...
    'Label',                    sprintf('Outflow Crest: %.2f m', crestElev_m), ...
    'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment',   'bottom', ...
    'DisplayName',              'Outflow Crest');

% --- Dummy patches for legend entries ---
patch(ax, NaN, NaN, [0.68 0.85 0.90], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Wet Season (May–Oct)');
patch(ax, NaN, NaN, [0.98 0.88 0.60], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Dry Season (Nov–Apr)');

hold(ax, 'off');
xlabel(ax, 'Time');
ylabel(ax, 'Water Surface Elevation (m)');
title(ax, sprintf('Observed vs Modeled Pond Elevation (%s)', modelInterval));
legend(ax, 'Location', 'best');
grid(ax, 'on');
%% 1:1 scatter plot
figure('Name','Validation Scatter Plot','Color','w');
scatter(obs, model, 30, 'filled');
hold on
minVal = min([obs; model]);
maxVal = max([obs; model]);
plot([minVal maxVal], [minVal maxVal], 'k--', 'LineWidth', 1.2);
xlabel('Observed Elevation (ft)');
ylabel('Modeled Elevation (ft)');
title(sprintf('Validation Scatter Plot (R^2 = %.3f, RMSE = %.3f ft, NSE = %.3f)', R2, RMSE, NSE));
grid on
axis equal

%% Save validation results
timestampStr = char(datetime('now','Format','yyyyMMdd_HHmmss'));
validationFile = ['HydroBal_Validation_' modelInterval '_' timestampStr '.xlsx'];

metricsTable = table(R2, RMSE, NSE, numel(obs), string(modelSheet), string(modelInterval), ...
    'VariableNames', {'R2','RMSE_ft','NSE','MatchedPoints','ModeledSheet','Interval'});

comparisonTable = timetable2table(combinedTT, 'ConvertRowTimes', true);
comparisonTable.Properties.VariableNames{1} = 'Time';

writetable(metricsTable, validationFile, 'Sheet', 'Metrics');
writetable(comparisonTable, validationFile, 'Sheet', 'Comparison');

fprintf('\nValidation results saved to: %s\n', validationFile);
