%% Hydro_Calibration_script.m
%% ---------------- USER SETTINGS ----------------
waterFile   = 'Countywaterlevel.csv';
weatherFile = 'Weather.csv';

Nsim = 15000;               % number of parameter sets to test
targetStep = hours(1);     % aggregate to hourly
baseElev_ft = 22.7;        % datum offset used in HydroBal

% Parameter bounds
bounds.Ks      = [0.0005, 0.002];
bounds.psi_f   = [0.05, 0.50];
bounds.dtheta  = [0.10, 0.30];
bounds.CN      = [65, 95];
bounds.Bk      = [0.08, 0.15];
bounds.B2_min  = [1211, 1218];
bounds.B2_max  = [1320, 1335];
bounds.lambda  = [0.70, 0.90];
bounds.c_b     = [70, 150];
bounds.K_base  = [0.001, 0.2];

%% ---------------- READ DATA ----------------
WLraw = read_any_table(waterFile);
Wraw  = read_any_table(weatherFile);

WL = standardize_waterlevel(WLraw);
W  = standardize_weather(Wraw);

%% ---------------- TRIM WATER LEVEL DATA ----------------
cutoffTime = datetime(2024,10,25,15,15,0);

WL = WL(WL.Time <= cutoffTime, :);

fprintf('Water level trimmed to %s\n', string(cutoffTime));
fprintf('Remaining WL records: %d\n', height(WL));

%% ---------------- CHECK ORIGINAL INTERVALS ----------------
dtWL = median(diff(WL.Time));
dtW  = median(diff(W.Time));

fprintf('\nNative interval - Water level: %.2f minutes\n', minutes(dtWL));
fprintf('Native interval - Weather:     %.2f minutes\n', minutes(dtW));

%% ---------------- CONVERT TO TIMETABLES ----------------
ttWL = timetable(WL.Time, WL.WaterLevel_ft, 'VariableNames', {'WaterLevel_ft'});
ttW  = timetable(W.Time, W.Temperature_F, W.Humidity_pct, W.WindSpeed_mph, ...
                 W.SolarRadiation_Wm2, W.Rainfall_in, ...
                 'VariableNames', {'Temperature_F','Humidity_pct','WindSpeed_mph','SolarRadiation_Wm2','Rainfall_in'});

ttWL = sortrows(ttWL);
ttW  = sortrows(ttW);

%% ---------------- AGGREGATE TO HOURLY ----------------
% Water level: hourly mean
ttWL_hr = retime(ttWL, 'hourly', 'mean');

% Weather:
% mean for temp/humidity/wind/solar
% sum for rainfall
ttW_hr_mean = retime(ttW(:, {'Temperature_F','Humidity_pct','WindSpeed_mph','SolarRadiation_Wm2'}), 'hourly', 'mean');
ttW_hr_sum  = retime(ttW(:, {'Rainfall_in'}), 'hourly', 'sum');
ttW_hr = synchronize(ttW_hr_mean, ttW_hr_sum);

%% ---------------- ALIGN COMMON PERIOD ----------------
TT = synchronize(ttWL_hr, ttW_hr, 'intersection');
TT = rmmissing(TT);

if height(TT) < 200
    error('Too few overlapping hourly records after alignment. Check timestamps and coverage.');
end

fprintf('Common hourly records: %d\n', height(TT));
fprintf('Common period: %s to %s\n', string(TT.Time(1)), string(TT.Time(end)));

%% ---------------- 60/40 TIME SPLIT ----------------
n = height(TT);
nCal = floor(0.60 * n);

TT_cal = TT(1:nCal, :);
TT_val = TT(nCal+1:end, :);

fprintf('\nCalibration rows: %d\n', height(TT_cal));
fprintf('Validation rows:  %d\n', height(TT_val));

%% ---------------- MONTE CARLO CALIBRATION ----------------
paramStore = nan(Nsim, 10);
scoreRMSE  = nan(Nsim, 1);
scoreNSE   = nan(Nsim, 1);
scoreR2    = nan(Nsim, 1);

fprintf('\nRunning calibration with %d parameter sets...\n', Nsim);

% LHS Design Matrix: Generate full space-filling sample before run
lhsSample = lhsdesign (Nsim, 10,'smooth','on','criterion','maximin');

for i = 1:Nsim
    params = map_lhs_to_params(lhsSample(i,:), bounds);
    try
        initElev_cal = TT_cal.WaterLevel_ft(1);

        [depth_cal, ~, ~] = HydroBal( ...
            TT_cal.Time, ...
            TT_cal.Temperature_F, ...
            TT_cal.Humidity_pct, ...
            TT_cal.WindSpeed_mph, ...
            TT_cal.SolarRadiation_Wm2, ...
            TT_cal.Rainfall_in, ...
            initElev_cal, ...
            params);

        sim_cal_ft = baseElev_ft + depth_cal(:) * 3.281;
        obs_cal_ft = TT_cal.WaterLevel_ft(:);

        [r2, rmse, nse] = calc_metrics(obs_cal_ft, sim_cal_ft);

        paramStore(i,:) = [params.Ks,params.psi_f, params.dtheta ...
                   params.CN, params.Bk,params.B2_min,params.B2_max ...
                   params.lambda,  params.c_b,params.K_base]; 
        scoreNSE(i)  = nse;
        scoreR2(i)   = r2;
        scoreRMSE(i)    = rmse;
    catch ME
    fprintf('Run %d failed: %s\n', i, ME.message);
    end
end

resCal = array2table([paramStore scoreR2 scoreRMSE scoreNSE], ...
    'VariableNames', {'Ks','psi_f','dtheta','CN','Bk','B2_min','B2_max' ...
                  'lambda','c_b', 'K_base',...
                  'R2_cal','RMSE_cal','NSE_cal'});

resCal = rmmissing(resCal);
resCal = sortrows(resCal, 'NSE_cal', 'descend');

if isempty(resCal)
    error('No successful calibration runs.');
end

best = resCal(1,:);

fprintf('\nBest calibration parameters:\n');
disp(best)

%% ---------------- VALIDATION ----------------
bestParams.Ks     = best.Ks;
bestParams.psi_f  = best.psi_f;
bestParams.dtheta = best.dtheta;
bestParams.CN     = best.CN;
bestParams.Bk     = best.Bk;
bestParams.B2_min = best.B2_min;
bestParams.B2_max = best.B2_max;
bestParams.lambda = best.lambda;
bestParams.c_b    = best.c_b;
bestParams.K_base = best.K_base;

initElev_val = TT_val.WaterLevel_ft(1);

[depth_val, ~, flux_val] = HydroBal( ...
    TT_val.Time, TT_val.Temperature_F, TT_val.Humidity_pct, ...
    TT_val.WindSpeed_mph, TT_val.SolarRadiation_Wm2, ...
    TT_val.Rainfall_in, initElev_val, bestParams);

sim_val_ft = baseElev_ft + depth_val(:) * 3.281;
obs_val_ft = TT_val.WaterLevel_ft(:);

[R2_val, RMSE_val, NSE_val] = calc_metrics(obs_val_ft, sim_val_ft);

fprintf('Ks      = %.5f m/hr\n', best.Ks);
fprintf('psi_f   = %.4f m\n',    best.psi_f);
fprintf('dtheta  = %.4f\n',      best.dtheta);
fprintf('CN      = %.2f\n',      best.CN);
fprintf('Bk      = %.4f\n',      best.Bk);
fprintf('B2_min  = %.4f\n',      best.B2_min);
fprintf('B2_max  = %.4f\n',      best.B2_max);
fprintf('lambda  = %.4f\n',      best.lambda);
fprintf('c_b     = %.4f\n',      best.c_b);
fprintf('K_base  = %.4f\n',      best.K_base);

fprintf('\nValidation metrics:\n');
fprintf('R^2  = %.4f\n',     R2_val);
fprintf('RMSE = %.4f ft\n',  RMSE_val);
fprintf('NSE  = %.4f\n',     NSE_val);

bias_ft = mean(sim_val_ft - obs_val_ft);
fprintf('Validation bias    = %.3f ft\n', bias_ft);
fprintf('Mean observed      = %.3f ft\n', mean(obs_val_ft));
fprintf('Mean simulated     = %.3f ft\n', mean(sim_val_ft));
fprintf('Max observed       = %.3f ft\n', max(obs_val_ft));
fprintf('Max simulated      = %.3f ft\n', max(sim_val_ft));
fprintf('Min observed       = %.3f ft\n', min(obs_val_ft));
fprintf('Min simulated      = %.3f ft\n', min(sim_val_ft));

%% ---------------- RE-RUN BEST PARAMS ON CALIBRATION PERIOD ----------------
initElev_cal = TT_cal.WaterLevel_ft(1);

[depth_cal_best, ~, flux_cal] = HydroBal( ...
    TT_cal.Time, TT_cal.Temperature_F, TT_cal.Humidity_pct, ...
    TT_cal.WindSpeed_mph, TT_cal.SolarRadiation_Wm2, ...
    TT_cal.Rainfall_in, initElev_cal, bestParams);

sim_cal_ft = baseElev_ft + depth_cal_best(:) * 3.281;
obs_cal_ft = TT_cal.WaterLevel_ft(:);

[R2_cal_best, RMSE_cal_best, NSE_cal_best] = calc_metrics(obs_cal_ft, sim_cal_ft);

fprintf('\nCalibration period metrics (best params):\n');
fprintf('R^2  = %.4f\n',    R2_cal_best);
fprintf('RMSE = %.4f ft\n', RMSE_cal_best);
fprintf('NSE  = %.4f\n',    NSE_cal_best);

%% ---------------- SAVE RESULTS ----------------
results = struct();
results.bestParams          = bestParams;
results.bestCalibrationRow  = best;
results.validation.R2       = R2_val;
results.validation.RMSE_ft  = RMSE_val;
results.validation.NSE      = NSE_val;
results.calibrationTable    = resCal;
results.TT_cal              = TT_cal;
results.TT_val              = TT_val;
results.sim_val_ft          = sim_val_ft;
results.obs_val_ft          = obs_val_ft;
results.flux_val            = flux_val;
results.sim_cal_ft          = sim_cal_ft;
results.obs_cal_ft          = obs_cal_ft;
results.flux_cal            = flux_cal;
results.cal.R2              = R2_cal_best;
results.cal.RMSE_ft         = RMSE_cal_best;
results.cal.NSE             = NSE_cal_best;

save('HydroBal_calibration_results.mat', 'results');
writetable(resCal, 'HydroBal_calibration_ranked.csv');
%% ---------------- QUICK PLOT ----------------
% Convert ft to meters for plotting
pondBottom_m = baseElev_ft / 3.281;
obs_val_m    = obs_val_ft / 3.281;
sim_val_m    = sim_val_ft / 3.281;
crestElev_m  = 8.55;

figure('Name', 'Calibration Validation', 'Color', 'w');
axCal = axes;
hold(axCal, 'on');

% --- Seasonal shading ---
tVec     = TT_val.Time;
yr_start = year(tVec(1));
yr_end   = year(tVec(end));

yPad  = 0.1;
yLow  = min([obs_val_m; sim_val_m]) - yPad;
yHigh = max([obs_val_m; sim_val_m]) + yPad;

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
        patch(axCal, ...
            [wetStart wetEnd wetEnd wetStart], ...
            [yLow yLow yHigh yHigh], ...
            [0.68 0.85 0.90], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry1Start < dry1End
        patch(axCal, ...
            [dry1Start dry1End dry1End dry1Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry2Start < dry2End
        patch(axCal, ...
            [dry2Start dry2End dry2End dry2Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end
end

% --- Elevation lines ---
plot(axCal, tVec, obs_val_m, 'k-', 'LineWidth', 1.2, 'DisplayName', 'Observed');
plot(axCal, tVec, sim_val_m, 'b-', 'LineWidth', 1.2, 'DisplayName', 'Simulated');

% --- Outflow crest reference ---
yline(axCal, crestElev_m, 'r--', 'LineWidth', 1.4, ...
    'Label',                    sprintf('Outflow Crest: %.2f m', crestElev_m), ...
    'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment',   'bottom', ...
    'DisplayName',              'Outflow Crest');

% --- Dummy patches for legend ---
patch(axCal, NaN, NaN, [0.68 0.85 0.90], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Wet Season (May–Oct)');
patch(axCal, NaN, NaN, [0.98 0.88 0.60], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Dry Season (Nov–Apr)');

hold(axCal, 'off');
xlabel(axCal, 'Time', 'FontSize', 14, 'FontWeight', 'bold');
ylabel(axCal, 'Water Surface Elevation (m)', 'FontSize', 14, 'FontWeight', 'bold');
set(axCal, 'FontSize', 12);
title(axCal, sprintf('Validation | R^2 = %.3f, RMSE = %.3f ft, NSE = %.3f', ...
    R2_val, RMSE_val, NSE_val));
legend(axCal, 'Location', 'best', 'FontSize', 12);
grid(axCal, 'on');
%% ---------------- RE-RUN BEST PARAMS ON CALIBRATION PERIOD ----------------
% HydroBal is run inside the loop for scoring only; re-run once here
% with best parameters so we have the calibration time series for plotting

initElev_cal = TT_cal.WaterLevel_ft(1);

[depth_cal_best, ~, flux_cal] = HydroBal( ...
    TT_cal.Time, ...
    TT_cal.Temperature_F, ...
    TT_cal.Humidity_pct, ...
    TT_cal.WindSpeed_mph, ...
    TT_cal.SolarRadiation_Wm2, ...
    TT_cal.Rainfall_in, ...
    initElev_cal, ...
    bestParams);

sim_cal_ft = baseElev_ft + depth_cal_best(:) * 3.281;
obs_cal_ft = TT_cal.WaterLevel_ft(:);

[R2_cal_best, RMSE_cal_best, NSE_cal_best] = calc_metrics(obs_cal_ft, sim_cal_ft);

fprintf('\nCalibration period metrics (best params):\n');
fprintf('R^2  = %.4f\n', R2_cal_best);
fprintf('RMSE = %.4f ft\n', RMSE_cal_best);
fprintf('NSE  = %.4f\n', NSE_cal_best);

%% ---------------- CALIBRATION PLOT ----------------
obs_cal_m = obs_cal_ft / 3.281;
sim_cal_m = sim_cal_ft / 3.281;

figure('Name', 'Calibration Period', 'Color', 'w');
axCalPlt = axes;
hold(axCalPlt, 'on');

% --- Seasonal shading ---
tVec_cal  = TT_cal.Time;
yr_start  = year(tVec_cal(1));
yr_end    = year(tVec_cal(end));

yPad  = 0.1;
yLow  = min([obs_cal_m; sim_cal_m]) - yPad;
yHigh = max([obs_cal_m; sim_cal_m]) + yPad;

for yr = yr_start : yr_end

    % Wet season: May 1 – Oct 31
    wetStart = max(datetime(yr,  5,  1),              tVec_cal(1));
    wetEnd   = min(datetime(yr, 10, 31, 23, 59, 0),   tVec_cal(end));

    % Dry season block 1: Nov 1 (prior year) – Apr 30 (this year)
    dry1Start = max(datetime(yr-1, 11,  1),            tVec_cal(1));
    dry1End   = min(datetime(yr,    4, 30, 23, 59, 0), tVec_cal(end));

    % Dry season block 2: Nov 1 (this year) – Apr 30 (next year)
    dry2Start = max(datetime(yr,   11,  1),            tVec_cal(1));
    dry2End   = min(datetime(yr+1,  4, 30, 23, 59, 0), tVec_cal(end));

    if wetStart < wetEnd
        patch(axCalPlt, ...
            [wetStart wetEnd wetEnd wetStart], ...
            [yLow yLow yHigh yHigh], ...
            [0.68 0.85 0.90], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry1Start < dry1End
        patch(axCalPlt, ...
            [dry1Start dry1End dry1End dry1Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry2Start < dry2End
        patch(axCalPlt, ...
            [dry2Start dry2End dry2End dry2Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end
end

% --- Elevation lines ---
plot(axCalPlt, tVec_cal, obs_cal_m, 'k-', 'LineWidth', 1.2, 'DisplayName', 'Observed');
plot(axCalPlt, tVec_cal, sim_cal_m, 'b-', 'LineWidth', 1.2, 'DisplayName', 'Simulated');

% --- Outflow crest reference ---
yline(axCalPlt, crestElev_m, 'r--', 'LineWidth', 1.4, ...
    'Label',                    sprintf('Outflow Crest: %.2f m', crestElev_m), ...
    'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment',   'bottom', ...
    'DisplayName',              'Outflow Crest');

% --- Dummy patches for legend ---
patch(axCalPlt, NaN, NaN, [0.68 0.85 0.90], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Wet Season (May–Oct)');
patch(axCalPlt, NaN, NaN, [0.98 0.88 0.60], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Dry Season (Nov–Apr)');

hold(axCalPlt, 'off');
xlabel(axCalPlt, 'Time', 'FontSize', 14, 'FontWeight', 'bold');
ylabel(axCalPlt, 'Water Surface Elevation (m)', 'FontSize', 14, 'FontWeight', 'bold');
set(axCalPlt, 'FontSize', 12);
title(axCalPlt, sprintf('Calibration | R^2 = %.3f, RMSE = %.3f ft, NSE = %.3f', ...
    R2_cal_best, RMSE_cal_best, NSE_cal_best));
legend(axCalPlt, 'Location', 'best', 'FontSize', 12);
grid(axCalPlt, 'on');
%% -----------------Global Sensitivity Analysis----------
% Unfiltered Data Preservation 
resGSA = array2table([paramStore scoreR2 scoreRMSE scoreNSE], ...
    'VariableNames', {'Ks','psi_f','dtheta','CN','Bk','B2_min','B2_max' ...
                      'lambda','c_b','K_base', ...
                      'R2_cal','RMSE_cal','NSE_cal'});%'Kc'
resGSA = rmmissing(resGSA);
%% ---------------- PARAMETER SENSITIVITY----------------------
% Initial Parameter Sensitivity Screening
hydroParams = {'Ks','psi_f','dtheta','CN','Bk','B2_min','B2_max','lambda','c_b','K_base'};%,'Kc'

sensHydro_RMSE_cal =sensitivity_plots( ...
    resCal, hydroParams, 'RMSE_cal', 'Hydro_Cal', ...
    'TopFrac', 0.10, 'MinTopN', 10, 'ExportCSV', true);

resCal_NSE_cal = sortrows(resCal, 'NSE_cal', 'descend');

sensHydro_NSE_cal = sensitivity_plots( ...
    resCal, hydroParams, 'NSE_cal', 'Hydro_Cal', ...
    'TopFrac', 0.10, 'MinTopN', 10, 'ExportCSV', true);

% Global Sensitvity Analysis : Unbiased LHS Sampling
sensHydro_RMSE_GSA =sensitivity_plots( ...
    resGSA, hydroParams, 'RMSE_cal', 'Hydro_GSA', ...
    'TopFrac', 0.10, 'MinTopN', 10, 'ExportCSV', true);

sensHydro_NSE_GSA = sensitivity_plots( ...
    resGSA, hydroParams, 'NSE_cal', 'Hydro_GSA', ...
    'TopFrac', 0.10, 'MinTopN', 10, 'ExportCSV', true);
%% ================= LOCAL FUNCTIONS =================

function T = read_any_table(f)
    [~,~,ext] = fileparts(f);

    switch lower(ext)
        case {'.xlsx','.xls','.csv'}
            opts = detectImportOptions(f, 'VariableNamingRule', 'preserve');
            T = readtable(f, opts);
        otherwise
            error('Unsupported file type: %s', ext);
    end

    T = rmmissing(T, 'MinNumMissing', width(T));

    keepCols = false(1, width(T));
    for j = 1:width(T)
        col = T{:,j};
        if isnumeric(col)
            keepCols(j) = any(~isnan(col));
        elseif isdatetime(col)
            keepCols(j) = any(~isnat(col));
        elseif iscell(col)
            keepCols(j) = any(~cellfun(@isempty, col));
        elseif isstring(col)
            keepCols(j) = any(strlength(strtrim(col)) > 0);
        else
            keepCols(j) = true;
        end
    end
    T = T(:, keepCols);
end

function WL = standardize_waterlevel(T)
    vars = string(T.Properties.VariableNames);
    varsLow = lower(strtrim(vars));

    timeIdx = find(varsLow == "time", 1, 'first');
    wlIdx   = find(varsLow == "elevation" | varsLow == "waterlevel" | ...
                   varsLow == "stage" | varsLow == "level", 1, 'first');

    if isempty(timeIdx)
        timeIdx = find(contains(varsLow, "time") | contains(varsLow, "date"), 1, 'first');
    end
    if isempty(wlIdx)
        wlIdx = find(contains(varsLow, "elev") | contains(varsLow, "water") | ...
                     contains(varsLow, "stage") | contains(varsLow, "level"), 1, 'first');
    end

    if isempty(timeIdx)
        disp('Water-level columns found:')
        disp(vars')
        error('Could not identify a time column in water level file.');
    end
    if isempty(wlIdx)
        disp('Water-level columns found:')
        disp(vars')
        error('Could not identify a water level column in water level file.');
    end

    WL = T(:, [timeIdx, wlIdx]);
    WL.Properties.VariableNames = {'Time','WaterLevel_ft'};

    WL.Time = make_datetime(WL.Time);
    WL.WaterLevel_ft = double(WL.WaterLevel_ft);
    WL = rmmissing(WL);
end

function W = standardize_weather(T)
    vars = string(T.Properties.VariableNames);
    varsLow = lower(strtrim(vars));

    timeIdx = find(varsLow == "time", 1, 'first');
    tempIdx = find(varsLow == "temperature", 1, 'first');
    rhIdx   = find(varsLow == "humidity", 1, 'first');
    windIdx = find(varsLow == "wind_speed" | varsLow == "windspeed", 1, 'first');
    solIdx  = find(varsLow == "solarradiation" | varsLow == "solar_radiation", 1, 'first');
    rainIdx = find(varsLow == "rainfall" | varsLow == "precipitation", 1, 'first');

    if isempty(timeIdx), timeIdx = find(contains(varsLow, "time") | contains(varsLow, "date"), 1, 'first'); end
    if isempty(tempIdx), tempIdx = find(contains(varsLow, "temp"), 1, 'first'); end
    if isempty(rhIdx),   rhIdx   = find(contains(varsLow, "humid"), 1, 'first'); end
    if isempty(windIdx), windIdx = find(contains(varsLow, "wind"), 1, 'first'); end
    if isempty(solIdx),  solIdx  = find(contains(varsLow, "solar") | contains(varsLow, "radiation"), 1, 'first'); end
    if isempty(rainIdx), rainIdx = find(contains(varsLow, "rain") | contains(varsLow, "precip"), 1, 'first'); end

    if isempty(timeIdx) || isempty(tempIdx) || isempty(rhIdx) || isempty(windIdx) || isempty(solIdx) || isempty(rainIdx)
        disp('Weather columns found:')
        disp(vars')
        error('Could not identify all required weather columns.');
    end

    W = T(:, [timeIdx, tempIdx, rhIdx, windIdx, solIdx, rainIdx]);
    W.Properties.VariableNames = {'Time','Temperature_F','Humidity_pct','WindSpeed_mph','SolarRadiation_Wm2','Rainfall_in'};

    W.Time = make_datetime(W.Time);
    W.Temperature_F = double(W.Temperature_F);
    W.Humidity_pct = double(W.Humidity_pct);
    W.WindSpeed_mph = double(W.WindSpeed_mph);
    W.SolarRadiation_Wm2 = double(W.SolarRadiation_Wm2);
    W.Rainfall_in = double(W.Rainfall_in);
    W = rmmissing(W);
end

function dt = make_datetime(x)
    if isdatetime(x)
        dt = x;
        return
    end

    if isnumeric(x)
        try
            dt = datetime(x, 'ConvertFrom', 'excel');
        catch
            dt = datetime(x, 'ConvertFrom', 'datenum');
        end
        return
    end

    if iscell(x)
        x = string(x);
    end

    if ischar(x)
        x = string(x);
    end

    if isstring(x)
        x = strtrim(x);
        try
            dt = datetime(x, 'InputFormat', 'M/d/yyyy H:mm', 'Format', 'yyyy-MM-dd HH:mm:ss');
        catch
            dt = datetime(x);
        end
        return
    end

    error('Unsupported time format.');
end

function params = map_lhs_to_params(u, bounds)
    params.Ks         = 10^(log10(bounds.Ks(1)) + u(1)  * (log10(bounds.Ks(2))    - log10(bounds.Ks(1))));
    params.psi_f      = bounds.psi_f(1)         + u(2)  * (bounds.psi_f(2)        - bounds.psi_f(1));
    params.dtheta     = bounds.dtheta(1)        + u(3)  * (bounds.dtheta(2) - bounds.dtheta(1));
    params.CN         = bounds.CN(1)            + u(4)  * (bounds.CN(2)     - bounds.CN(1));
    params.Bk         = bounds.Bk(1)            + u(5)  * (bounds.Bk(2)     - bounds.Bk(1));
    params.B2_min     = bounds.B2_min(1)        + u(6)  * (bounds.B2_min(2)     - bounds.B2_min(1));
    params.B2_max     = bounds.B2_max(1)        + u(7)  * (bounds.B2_max(2)     - bounds.B2_max(1));
    params.lambda     = bounds.lambda(1)        + u(8)  * (bounds.lambda(2) - bounds.lambda(1));
    params.c_b        = bounds.c_b(1)           + u(9)  * (bounds.c_b(2)    - bounds.c_b(1));
    params.K_base     = bounds.K_base(1)        + u(10) * (bounds.K_base(2) - bounds.K_base(1));
end

function [R2, RMSE, NSE] = calc_metrics(obs, sim)
    obs = obs(:);
    sim = sim(:);
    good = ~(isnan(obs) | isnan(sim));
    obs = obs(good);
    sim = sim(good);

    if numel(obs) < 3
        R2 = NaN; RMSE = NaN; NSE = NaN;
        return
    end

    RMSE = sqrt(mean((sim - obs).^2));

    cc = corrcoef(obs, sim);
    if all(size(cc) == [2 2])
        R2 = cc(1,2)^2;
    else
        R2 = NaN;
    end

    denom = sum((obs - mean(obs)).^2);
    if denom > 0
        NSE = 1 - sum((obs - sim).^2) / denom;
    else
        NSE = NaN;
    end
end
