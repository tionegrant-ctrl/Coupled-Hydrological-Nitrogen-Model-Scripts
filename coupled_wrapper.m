function [Y_composite, Y_species] = coupled_wrapper(paramVec, fixedData)
% COUPLED_WRAPPER — GSA wrapper linking HydroBal and Nitrogen model
%
% Self-contained: on the first call of each MATLAB session this function
% reads Weather, Water Elevation and the Nitrogen observation
% Excels directly, renames columns to match internal expectations, and
% caches everything in a persistent variable.  All subsequent calls
% reuse the cache with zero file I/O.
%
% INPUTS
%   paramVec  : [1 x 23] row vector
%               [1:10]  — hydrological params (HydroBal)
%               [11:23] — nitrogen params (run_nitrogen_model)
%   fixedData : struct OR [] (triggers self-loading from Excel on 1st call)
%
% OUTPUTS
%   Y_composite : scalar weighted RMSE (lower = better); NaN on failure
%   Y_species   : struct  .RMSE_NH4 .RMSE_NO3 .RMSE_TKN .RMSE_ON
%
% FILE PATHS — edit the constants in build_fixed_data() below.
% =========================================================================

%% ---- Persistent cache + first-failure diagnostics ----------------------
persistent cachedFixedData failCount

if isempty(cachedFixedData)
    fprintf('[coupled_wrapper] First call — loading calibration data ...\n');
    cachedFixedData = build_fixed_data();
    fprintf('[coupled_wrapper] Data cached (%d hourly rows, %d obs months).\n', ...
        height(cachedFixedData.TT_cal), height(cachedFixedData.obsN_monthly));
end
if isempty(failCount), failCount = 0; end

if nargin < 2 || isempty(fixedData) || ~isfield(fixedData,'TT_cal')
    fixedData = cachedFixedData;
end

%% ---- Default outputs ---------------------------------------------------
Y_composite        = NaN;
Y_species.RMSE_NH4 = NaN;
Y_species.RMSE_NO3 = NaN;
Y_species.RMSE_TKN = NaN;
Y_species.RMSE_ON  = NaN;

try

    %% ---- STAGE 1: Unpack parameter vector --------------------------------
    hydroNames = {'Ks','psi_f','dtheta','CN','Bk', ...
                  'lambda','c_b','B2_min','B2_max','K_base'};
    nitroNames = {'k_min','theta_min','k_set', ...
                  'k_nit','KDO_nit','theta_nit', ...
                  'k_den','KDO_den','theta_den','k_DNRA', ...
                  'k_upt_nh4','k_upt_no3','f_upt_ON'};

    hydroParams = vec_to_struct(paramVec(1:10),  hydroNames);
    nitroParams = vec_to_struct(paramVec(11:23), nitroNames);

    %% ---- STAGE 2: Run HydroBal (hourly) ----------------------------------
    TT       = fixedData.TT_cal;
    initElev = fixedData.initElev_ft;

    [depth, Storage, flux, Air_Temp] = HydroBal( ...
        TT.Time, TT.Temperature_F, TT.Humidity_pct, ...
        TT.WindSpeed_mph, TT.SolarRadiation_Wm2, ...
        TT.Rainfall_mm, initElev, hydroParams);

    %% ---- STAGE 3: Aggregate hourly → monthly ----------------------------
    monthlyHydro = aggregate_hourly_to_monthly( ...
        TT.Time, depth(:), Storage(:), flux, Air_Temp(:));
    if isempty(monthlyHydro), return; end

    %% ---- STAGE 4: Merge with observed N boundary conditions -------------
    modelMonths = merge_hydro_with_nitrogen_obs( ...
        monthlyHydro, fixedData.obsN_monthly);
    if isempty(modelMonths), return; end

    %% ---- STAGE 4b: Trim to observation overlap window ------------------
    firstObs = find( ~isnan(modelMonths.Pond_NH4) & ...
                     ~isnan(modelMonths.Pond_NO3) & ...
                     ~isnan(modelMonths.Pond_TKN), 1, 'first' );

    if isempty(firstObs) || (height(modelMonths) - firstObs) < 3
        % No usable overlap between hydro and N obs periods
        return
    end
    modelMonths = modelMonths(firstObs:end, :);

    % FIX: Fill NaN inlet concentrations between sampling months.
    %      run_nitrogen_model errors on any NaN in Cin1/Cin2 forcing.
    inletCols = {'In1_NH4','In1_NO3','In1_TKN', ...
                 'In2_NH4','In2_NO3','In2_TKN'};
    for ci = 1:numel(inletCols)
        col = inletCols{ci};
        if ismember(col, modelMonths.Properties.VariableNames)
            modelMonths.(col) = fillmissing(modelMonths.(col), ...
                'linear', 'EndValues', 'nearest');
        end
    end

    if height(modelMonths) < 4, return; end

    %% ---- STAGE 5: Run nitrogen model ------------------------------------
    resN = run_nitrogen_model(modelMonths, nitroParams);

    %% ---- STAGE 6: Performance metrics ----------------------------------
    % Skip row 1 — used as initial condition, same as calibration script.
    scoreIdx = 2:height(modelMonths);

    obsNH4 = modelMonths.Pond_NH4(scoreIdx);
    obsNO3 = modelMonths.Pond_NO3(scoreIdx);
    obsTKN = modelMonths.Pond_TKN(scoreIdx);
    obsON  = max(obsTKN - obsNH4, 0);

    simNH4 = resN.NH4_mgL(scoreIdx);
    simNO3 = resN.NO3_mgL(scoreIdx);
    simTKN = resN.TKN_mgL(scoreIdx);
    simON  = resN.ON_mgL(scoreIdx);

    rmse_nh4 = calc_rmse(obsNH4, simNH4);
    rmse_no3 = calc_rmse(obsNO3, simNO3);
    rmse_tkn = calc_rmse(obsTKN, simTKN);
    rmse_on  = calc_rmse(obsON,  simON);

    if any(isnan([rmse_nh4, rmse_no3, rmse_tkn]))
        return   % insufficient obs coverage for scoring
    end

    % Normalised RMSE — same weighting as calibration objective function
    sNH4 = rmse_nh4 / max(mean(obsNH4,'omitnan'), 1e-6);
    sNO3 = rmse_no3 / max(mean(obsNO3,'omitnan'), 1e-6);

    Y_composite = 0.50*sNH4 + 0.50*sNO3;

    Y_species.RMSE_NH4 = rmse_nh4;
    Y_species.RMSE_NO3 = rmse_no3;
    Y_species.RMSE_TKN = rmse_tkn;
    Y_species.RMSE_ON  = rmse_on;

catch ME
    % Print the first 5 unique failures for diagnosis, then go silent.
    failCount = failCount + 1;
    if failCount <= 5
        fprintf('[coupled_wrapper] Failure #%d: %s\n', failCount, ME.message);
    end
end

end  % ===== end main function =============================================


%% =========================================================================
%% LOCAL FUNCTION: build_fixed_data
%% =========================================================================
function fixedData = build_fixed_data()

% ------------------------------------------------------------------
% >>>  CONFIGURE THESE SETTINGS  <<<
WEATHER_FILE    = 'Weather.xlsx';
WATERLEVEL_FILE = 'Countywaterlevel.xlsx';
NITROGEN_FILE   = 'Monthly Water Quailty-Nitrogen.xlsx';
BASE_ELEV_FT    = 22.7;
DEFAULT_INIT_FT = 27.66;
RAINFALL_UNIT   = 'inches';   % 'inches' or 'mm'  — must match Weather.xlsx
SPINUP_MONTHS   = 3;          % months of hydro spin-up before first N obs
% ------------------------------------------------------------------

%% Load nitrogen observations first (needed to set TT_cal trim window)
obsN_monthly = load_nitrogen_obs(NITROGEN_FILE);
firstObsDate = obsN_monthly.Month(1);

%% Hourly weather data
if ~isfile(WEATHER_FILE)
    error('coupled_wrapper:missingFile', 'Weather file not found: %s', WEATHER_FILE);
end
weatherData = readtable(WEATHER_FILE, 'VariableNamingRule', 'preserve');

srcCols = {'Time','Temperature','Humidity','Wind_speed','SolarRadiation','Rainfall'};
missing = srcCols(~ismember(srcCols, weatherData.Properties.VariableNames));
if ~isempty(missing)
    error('coupled_wrapper:missingColumns', ...
        'Weather file missing columns: %s', strjoin(missing,', '));
end

if ~isdatetime(weatherData.Time)
    try
        weatherData.Time = datetime(weatherData.Time);
    catch
        weatherData.Time = datetime(weatherData.Time,'InputFormat','MM/dd/yyyy HH:mm');
    end
end

% Convert rainfall units — HydroBal.m expects mm
switch lower(RAINFALL_UNIT)
    case 'inches'
        weatherData.Rainfall = weatherData.Rainfall * 25.4;
        fprintf('  Rainfall converted from inches to mm (x25.4).\n');
    case 'mm'
        % already in mm, no conversion needed
    otherwise
        error('coupled_wrapper:invalidUnit', ...
            'RAINFALL_UNIT must be ''mm'' or ''inches'', got: %s', RAINFALL_UNIT);
end

% Rename to internal convention
weatherData = renamevars(weatherData, ...
    {'Temperature','Humidity','Wind_speed','SolarRadiation','Rainfall'}, ...
    {'Temperature_F','Humidity_pct','WindSpeed_mph','SolarRadiation_Wm2','Rainfall_mm'});

TT_cal = table2timetable( ...
    weatherData(:,{'Time','Temperature_F','Humidity_pct', ...
                   'WindSpeed_mph','SolarRadiation_Wm2','Rainfall_mm'}), ...
    'RowTimes','Time');

%% Trim TT_cal: keep only SPINUP_MONTHS before first N obs → end
% This cuts HydroBal runtime from ~3 years to ~15 months per evaluation
% (~2.5x speedup) while retaining adequate hydro spin-up.
trimStart = dateshift(firstObsDate - calmonths(SPINUP_MONTHS), 'start','month');
if trimStart > TT_cal.Time(1)
    TT_cal = TT_cal(TT_cal.Time >= trimStart, :);
    fprintf('  TT_cal trimmed: start %s  (%d-month spin-up before N obs)\n', ...
        string(trimStart,'yyyy-MM-dd'), SPINUP_MONTHS);
end

fprintf('  Weather: %d hourly rows  (%s  →  %s)\n', height(TT_cal), ...
    string(TT_cal.Time(1),'yyyy-MM-dd'), string(TT_cal.Time(end),'yyyy-MM-dd'));

%% Initial pond water level
initElev_ft = DEFAULT_INIT_FT;
if isfile(WATERLEVEL_FILE)
    try
        wlData = readtable(WATERLEVEL_FILE,'Sheet','Waterlevel', ...
            'Range','A:B','VariableNamingRule','preserve');
        wlData = rmmissing(wlData);
        wlData.Properties.VariableNames = {'Time','Elevation'};
        if ~isdatetime(wlData.Time)
            try wlData.Time = datetime(wlData.Time);
            catch; wlData.Time = datetime(wlData.Time,'InputFormat','MM/dd/yyyy HH:mm'); end
        end
        [dtMin, idxMin] = min(abs(wlData.Time - TT_cal.Time(1)));
        if dtMin <= hours(6)
            initElev_ft = wlData.Elevation(idxMin);
            fprintf('  Initial elevation: %.2f ft (observed, Δt=%s)\n', ...
                initElev_ft, string(dtMin));
        else
            fprintf('  Initial elevation: %.2f ft (default — nearest obs Δt=%s)\n', ...
                initElev_ft, string(dtMin));
        end
    catch wlErr
        fprintf('  Initial elevation: %.2f ft (default — %s)\n', ...
            initElev_ft, wlErr.message);
    end
else
    fprintf('  Initial elevation: %.2f ft (default — %s not found)\n', ...
        initElev_ft, WATERLEVEL_FILE);
end

%% Report nitrogen obs coverage
fprintf('  Nitrogen obs: %d months  (%s  →  %s)\n', height(obsN_monthly), ...
    string(obsN_monthly.Month(1),'yyyy-MM'), ...
    string(obsN_monthly.Month(end),'yyyy-MM'));

%% Validate overlap: trimmed weather must reach the N obs period
lastWeatherMonth = dateshift(TT_cal.Time(end),'start','month');
lastObsMonth     = obsN_monthly.Month(end);
if lastWeatherMonth < firstObsDate
    error('coupled_wrapper:noOverlap', ...
        ['Weather data ends (%s) before N obs start (%s). ' ...
         'Extend weather record or adjust SPINUP_MONTHS.'], ...
        string(lastWeatherMonth,'yyyy-MM'), string(firstObsDate,'yyyy-MM'));
end
overlapMonths = round(calmonths(between(firstObsDate, ...
    min(lastWeatherMonth, lastObsMonth), 'months')));
fprintf('  Scoring window: ~%d months overlap\n', overlapMonths);

%% Pack output
fixedData.TT_cal        = TT_cal;
fixedData.initElev_ft   = initElev_ft;
fixedData.baseElev_ft   = BASE_ELEV_FT;
fixedData.obsN_monthly  = obsN_monthly;

end  
%% =========================================================================
%% LOCAL FUNCTION: load_nitrogen_obs
%% Mirrors Nitrogen_MassBal.m Sections 2-3 exactly.
%% =========================================================================
function obsN = load_nitrogen_obs(obsFile)

if ~isfile(obsFile)
    error('coupled_wrapper:missingFile','Nitrogen obs file not found: %s', obsFile);
end

obsData = readtable(obsFile,'VariableNamingRule','preserve');
obsData.Properties.VariableNames = { ...
    'SamplingMonth','Year','Season','SampleLocation', ...
    'NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'};

monthStrings = strcat(string(obsData.SamplingMonth)," 1 ",string(obsData.Year));
obsData.Month = NaT(height(obsData),1);
for ii = 1:height(obsData)
    try
        obsData.Month(ii) = datetime(monthStrings(ii), ...
            'InputFormat','MMMM d yyyy','Locale','en_US');
    catch
        try
            obsData.Month(ii) = datetime(monthStrings(ii), ...
                'InputFormat','MMM d yyyy','Locale','en_US');
        catch 
        end
    end
end

obsData = obsData(~isnat(obsData.Month),:);
obsData = sortrows(obsData,{'Month','SampleLocation'});
obsData.SampleLocation = string(obsData.SampleLocation);

obsMonthly = groupsummary(obsData,{'Month','SampleLocation'},'mean', ...
    {'NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'});
obsMonthly.Properties.VariableNames = ...
    strrep(obsMonthly.Properties.VariableNames,'mean_','');
obsMonthly.SampleLocation = string(obsMonthly.SampleLocation);

Inlet1       = obsMonthly(obsMonthly.SampleLocation=="Inlet 1",:);
Inlet2       = obsMonthly(obsMonthly.SampleLocation=="Inlet 2",:);
Shallow_Pond = obsMonthly(obsMonthly.SampleLocation=="Sp3",:);
Deep_Pond    = obsMonthly(obsMonthly.SampleLocation=="Sp5",:);

pondA = Shallow_Pond(:,{'Month','NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'});
pondB = Deep_Pond(:,   {'Month','NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'});
pondA.Properties.VariableNames(2:end) = strcat("A_",pondA.Properties.VariableNames(2:end));
pondB.Properties.VariableNames(2:end) = strcat("B_",pondB.Properties.VariableNames(2:end));
InPond = outerjoin(pondA,pondB,'Keys','Month','MergeKeys',true,'Type','full');
vars = {'NH4N','NO3N','TKN','DON','pH','DO','TempC','EC'};
for i = 1:numel(vars)
    InPond.(vars{i}) = mean([InPond.("A_"+vars{i}),InPond.("B_"+vars{i})],2,'omitnan');
end
InPond = InPond(:,[{'Month'},vars]);

obsN = Inlet1(:,{'Month','NH4N','NO3N','TKN'});
obsN.Properties.VariableNames(2:end) = {'In1_NH4','In1_NO3','In1_TKN'};

tmp = Inlet2(:,{'Month','NH4N','NO3N','TKN'});
tmp.Properties.VariableNames(2:end) = {'In2_NH4','In2_NO3','In2_TKN'};
obsN = outerjoin(obsN,tmp,'Keys','Month','MergeKeys',true,'Type','full');

tmp = InPond(:,{'Month','NH4N','NO3N','TKN','DO'});
tmp.Properties.VariableNames(2:end) = {'Pond_NH4','Pond_NO3','Pond_TKN','Pond_DO'};
obsN = outerjoin(obsN,tmp,'Keys','Month','MergeKeys',true,'Type','left');

tmp = Shallow_Pond(:,{'Month','NH4N','NO3N','TKN'});
tmp.Properties.VariableNames(2:end) = {'Shallow_NH4','Shallow_NO3','Shallow_TKN'};
obsN = outerjoin(obsN,tmp,'Keys','Month','MergeKeys',true,'Type','left');

tmp = Deep_Pond(:,{'Month','NH4N','NO3N','TKN'});
tmp.Properties.VariableNames(2:end) = {'Deep_NH4','Deep_NO3','Deep_TKN'};
obsN = outerjoin(obsN,tmp,'Keys','Month','MergeKeys',true,'Type','left');

obsN.Shallow_ON = max(obsN.Shallow_TKN - obsN.Shallow_NH4,0);
obsN.Deep_ON    = max(obsN.Deep_TKN    - obsN.Deep_NH4,   0);
obsN = sortrows(obsN,'Month');

end  % load_nitrogen_obs


%% =========================================================================
%% LOCAL FUNCTION: aggregate_hourly_to_monthly
%% =========================================================================
function monthlyHydro = aggregate_hourly_to_monthly(Time, depth, Storage, flux, Air_Temp)

try
    tt = timetable(Time, depth, Storage, ...
        flux.In1_vol(:), flux.In2_vol(:), flux.Out_vol(:), ...
        flux.Runoff(:),  flux.ET_vol(:),  flux.Seep_vol(:), ...
        flux.Rain_vol(:), Air_Temp, ...
        'VariableNames',{'Depth_m','Storage_m3', ...
                         'In1_m3','In2_m3','Out_m3', ...
                         'Runoff_m3','ET_m3','Seep_m3','Rain_m3','Air_Temp'});

    tt_mean = retime(tt(:,{'Depth_m','Storage_m3','Air_Temp'}), ...
                     'monthly','mean','IncludedEdge','left');
    tt_sum  = retime(tt(:,{'In1_m3','In2_m3','Out_m3', ...
                            'Runoff_m3','ET_m3','Seep_m3','Rain_m3'}), ...
                     'monthly','sum','IncludedEdge','left');

    tt_monthly = synchronize(tt_mean, tt_sum);
    tt_monthly = rmmissing(tt_monthly);

    monthlyHydro = timetable2table(tt_monthly,'ConvertRowTimes',true);
    monthlyHydro.Properties.VariableNames{1} = 'Month';
    monthlyHydro.Month = dateshift(monthlyHydro.Month,'start','month');
catch
    monthlyHydro = table();
end

end  % aggregate_hourly_to_monthly


%% =========================================================================
%% LOCAL FUNCTION: merge_hydro_with_nitrogen_obs
%% =========================================================================
function modelMonths = merge_hydro_with_nitrogen_obs(monthlyHydro, obsN_monthly)
try
    modelMonths = outerjoin(monthlyHydro, obsN_monthly, ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths = sortrows(modelMonths,'Month');
    if ismember('Pond_DO', modelMonths.Properties.VariableNames)
        modelMonths.Pond_DO = fillmissing(modelMonths.Pond_DO, ...
            'linear','EndValues','nearest');
    end
catch
    modelMonths = table();
end

end  % merge_hydro_with_nitrogen_obs


%% =========================================================================
%% LOCAL FUNCTIONS: utilities
%% =========================================================================

function params = vec_to_struct(v, names)
    assert(numel(v)==numel(names), ...
        'vec_to_struct: %d values, %d names', numel(v), numel(names));
    params = struct();
    for j = 1:numel(names)
        params.(names{j}) = v(j);
    end
end

function rmse = calc_rmse(obs, sim)
    obs = obs(:); sim = sim(:);
    good = ~(isnan(obs)|isnan(sim));
    if sum(good) < 3, rmse = NaN; return; end
    rmse = sqrt(mean((sim(good)-obs(good)).^2));
end
