%% System_Processing.m
clc;clear;close all;
modelText = ['The Hydrological model was developed to calculate changes in water storage in ' ...
             'Aarans Pond in Tampa, Florida. using Metereological Data and observed elevation. '...
            'The following data columns are required to use this model: Temperature (Deg F),Relative Humidity (%),Windspeed(mph), Solar Radiation ( W/m^2),' ...
            'Rainfall (in) in hourly intervals and Water Elevation for Time 0. ' ...
            'The model will produce outputs for metric units. Enter the Excel filename with Weather Data:(e.g., Weather.xlsx)'];

% Select weather Excel file
[weatherFile, weatherPath] = uigetfile( ...
    {'*.xlsx;*.xls','Excel Files (*.xlsx, *.xls)'}, ...
    'Select Weather Data Excel File');

if isequal(weatherFile,0)
    error('No file selected. Operation canceled.');
end

filename = fullfile(weatherPath, weatherFile);

weatherData = readtable(filename);

requiredVars = {'Time','Temperature','Humidity','Wind_speed','SolarRadiation','Rainfall'};
for i = 1:numel(requiredVars)
    if ~ismember(requiredVars{i}, weatherData.Properties.VariableNames)
        error('Weather file is missing required column: %s', requiredVars{i});
    end
end

% Check if the weather data was loaded successfully
if isempty(weatherData)
    error('Failed to load weather data. Please check the filename and format.');
end
% Request Water Balance Start Time
prompt2 = {'Start Date-Time of Model time frame (MM/dd/yyyy HH:mm):'};
title2 = 'Input';
defaults2 ={'04/04/2024 10:00'};
userInput2 = inputdlg(prompt2,title2,1,defaults2);
if isempty(userInput2) || isempty(userInput2{1})
    error('No date-time entered. Operation canceled.');
end

startDate = datetime(userInput2{1}, 'InputFormat', 'MM/dd/yyyy HH:mm');
% Request Length of Water Balance Execution
prompt3 = {'Length of time for Model Run (days): '};
title3 ='Input';
default3 ={'1'};
userInput3 = inputdlg(prompt3,title3,1,default3);
if isempty(userInput3) || isempty(userInput3{1})
    error('No Time frame selected. Operation canceled.');
end
% Convert the length of time for the model run from days to hours
modelRunDays = str2double(userInput3{1});
if isnan(modelRunDays) || modelRunDays <= 0
    error('Model run length must be a positive numeric value in days.');
end
modelRunLength = modelRunDays * 24;

%End Date time calculation
endDate = startDate + hours(modelRunLength);
msg = sprintf('Model run will end on:\n%s', char(endDate,'MM/dd/yyyy HH:mm'));
h = msgbox(msg);
set(h,"WindowStyle",'modal');
uiwait(h);

% Collect Inital Pond Elevation
minElev_ft = 22.7;
defaultElev_ft = 27.66;   

choice = questdlg('Initial Pond Elevation known?', 'Confirm', 'Yes', 'No', 'Yes');

if strcmp(choice,'Yes')
    while true
        ansElev = inputdlg({'Enter elevation (ft):'}, 'Input', 1, {num2str(defaultElev_ft)});

        % Cancel -> use default
        if isempty(ansElev) || isempty(strtrim(ansElev{1}))
            elevation = defaultElev_ft;
            break
        end

        elevation = str2double(ansElev{1});

        % Check numeric
        if isnan(elevation)
            uiwait(warndlg('Elevation must be a numeric value. Please try again.','Invalid Input'));
            continue
        end

        % Check minimum elevation
        if elevation < minElev_ft
            uiwait(warndlg(sprintf('Minimum elevation is %.1f ft. Please re-enter.',minElev_ft),'Invalid Elevation'));
            continue
        end

        % Valid elevation
        break
    end
else
    % Default fallback
    elevation = defaultElev_ft;

    % Inform user (no second prompt)
    disp('Using observed elevation data if available...')

    if ~isfile('Countywaterlevel.xlsx')
        warning('Countywaterlevel.xlsx not found. Using default elevation %.2f ft.', elevation);

    else
        waterElevationData = readtable('Countywaterlevel.xlsx', ...
            'Sheet', 'Waterlevel', ...
            'Range', 'A:B', ...
            'VariableNamingRule', 'preserve');

        % Clean data
        waterElevationData = rmmissing(waterElevationData);

        % Force column names
        waterElevationData.Properties.VariableNames = {'Time','Elevation'};

        % Convert time
        if ~isdatetime(waterElevationData.Time)
            try
                waterElevationData.Time = datetime(waterElevationData.Time);
            catch
                waterElevationData.Time = datetime(waterElevationData.Time, ...
                    'InputFormat','MM/dd/yyyy HH:mm');
            end
        end

        % Check if startDate is within data range
        t_min = min(waterElevationData.Time);
        t_max = max(waterElevationData.Time);

        if startDate >= t_min && startDate <= t_max

            % Find nearest time
            [dtMin, idxMin] = min(abs(waterElevationData.Time - startDate));

            if dtMin <= minutes(15)
                elevation = waterElevationData.Elevation(idxMin);
                fprintf('Observed elevation used: %.2f ft\n', elevation);
            else
                warning('No close timestamp found. Using default elevation %.2f ft.', elevation);
            end

        else
            warning('Start time outside observed data range. Using default elevation %.2f ft.', elevation);
        end
    end
end
% Show result in modal message box
msg = sprintf(['Start: %s\n' ...
               'End: %s\n' ...
               'Initial Pond Elevation: %.2f ft'], ...
               char(startDate,'MM/dd/yyyy HH:mm'), ...
               char(endDate,'MM/dd/yyyy HH:mm'), ...
               elevation);

h = msgbox(msg, "Model Initial Parameters");
set(h, "WindowStyle", "modal");
uiwait(h);

%% Extract weather data within model execution period

if ~isdatetime(weatherData.Time)
    weatherData.Time = datetime(weatherData.Time);
end

idx = weatherData.Time >= startDate & weatherData.Time < endDate;
weatherWindow = weatherData(idx,:);

if isempty(weatherWindow)
    error('No weather data found within selected time range.');
end

% Time vector
Time_exec = weatherWindow.Time;

% Weather vectors
Temperature_exec    = weatherWindow.Temperature;
SolarRadiation_exec = weatherWindow.SolarRadiation;
Rainfall_exec       = weatherWindow.Rainfall;
Humidity_exec       = weatherWindow.Humidity;
Wind_speed_exec     = weatherWindow.Wind_speed;

% Send data to hydrological model
[depth, Storage, flux,Air_Temp] = HydroBal(Time_exec, Temperature_exec, Humidity_exec, ...
    Wind_speed_exec, SolarRadiation_exec, Rainfall_exec, elevation);

fprintf('\n==== Volume Diagnostics ====\n');
fprintf('Total Inflow 1: %.2f m^3\n', sum(flux.In1_vol));
fprintf('Total Inflow 2: %.2f m^3\n', sum(flux.In2_vol));
fprintf('Total Runoff  : %.2f m^3\n', sum(flux.Runoff));
fprintf('Total Rain    : %.2f m^3\n', sum(flux.Rain_vol));
fprintf('Total Outflow : %.2f m^3\n', sum(flux.Out_vol));
fprintf('Total ET      : %.2f m^3\n', sum(flux.ET_vol));
fprintf('Total Seepage : %.2f m^3\n', sum(flux.Seep_vol));

activeH2 = sum(flux.H2 > 0);
fprintf('\nInflow 2 active timesteps: %d of %d (%.2f%%)\n', ...
    activeH2, length(flux.H2), 100*activeH2/length(flux.H2));
%% Post-Processing: Plots and Output Data 
% Build timetable from model outputs
resultsTT = timetable( ...
    Time_exec(:), ...
    depth(:), ...
    Storage(:), ...
    flux.Rain_vol(:), ...
    flux.Runoff(:), ...
    flux.In1_vol(:), ...
    flux.In2_vol(:), ...
    flux.Out_vol(:), ...
    flux.ET_vol(:), ...
    flux.Seep_vol(:), ...
    Air_Temp(:),...
    'VariableNames', {'Depth_m','Storage_m3','Rain_m3','Runoff_m3','In1_m3','In2_m3','Out_m3','ET_m3','Seep_m3','Air_Temp'});

resultsAgg   = resultsTT;         
intervalTag  = 'hourly';
reportChoice = 'Hourly';

%Remove empty rows if aggregation creates them
resultsAgg = rmmissing(resultsAgg, 'DataVariables', resultsAgg.Properties.VariableNames);

% Convert timetable to table for export
resultsTable = timetable2table(resultsAgg, 'ConvertRowTimes', true);
resultsTable.Properties.VariableNames{1} = 'Time';

% Create plotting table
plotTime = resultsAgg.Time;

% Positive inflows and negative losses for stacked bar chart
stackData = [ ...
    resultsAgg.Rain_m3, ...
    resultsAgg.Runoff_m3, ...
    resultsAgg.In1_m3, ...
    resultsAgg.In2_m3, ...
   -resultsAgg.Out_m3, ...
   -resultsAgg.ET_m3, ...
   -resultsAgg.Seep_m3];

stackLabels = {'Rain','Runoff','Inflow 1','Inflow 2','Outflow','ET','Seepage'};

%% Plot 1: stacked flux graph
fig1 = figure('Name', 'Hydrologic Fluxes', 'Color', 'w');
bar(plotTime, stackData, 'stacked');
xlabel('Time');
ylabel('Volume per period (m^3)');
legend(stackLabels, 'Location','bestoutside');
set(gca, 'FontSize', 12);
grid on;

%% Plot 2: Water Elevation line graph
fig2 = figure('Name', 'Pond Water Elevation', 'Color', 'w');

% Convert depth [m] to water surface elevation [m]
% Pond bottom = 22.7 ft → 22.7 / 3.281 = 6.9185 m
pondBottom_m = 22.7 / 3.281;
waterElev_m  = resultsAgg.Depth_m + pondBottom_m;
crestElev_m  = 8.55;

ax2 = axes(fig2);
hold(ax2, 'on');

% --- Seasonal shading ---
tVec     = plotTime;
yr_start = year(tVec(1));
yr_end   = year(tVec(end));

yPad  = 0.1;
yLow  = min(waterElev_m) - yPad;
yHigh = max(waterElev_m) + yPad;

for yr = yr_start : yr_end

    % Wet season: May 1 – Oct 31 of this year
    wetStart = max(datetime(yr,  5,  1),             tVec(1));
    wetEnd   = min(datetime(yr, 10, 31, 23, 59, 0),  tVec(end));

    % Dry season block 1: Nov 1 (prior year) – Apr 30 (this year)
    dry1Start = max(datetime(yr-1, 11,  1),           tVec(1));
    dry1End   = min(datetime(yr,    4, 30, 23, 59, 0), tVec(end));

    % Dry season block 2: Nov 1 (this year) – Apr 30 (next year)
    % Catches the trailing dry months when data extends past Oct
    dry2Start = max(datetime(yr,   11,  1),            tVec(1));
    dry2End   = min(datetime(yr+1,  4, 30, 23, 59, 0), tVec(end));

    if wetStart < wetEnd
        patch(ax2, ...
            [wetStart wetEnd wetEnd wetStart], ...
            [yLow yLow yHigh yHigh], ...
            [0.68 0.85 0.90], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry1Start < dry1End
        patch(ax2, ...
            [dry1Start dry1End dry1End dry1Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end

    if dry2Start < dry2End
        patch(ax2, ...
            [dry2Start dry2End dry2End dry2Start], ...
            [yLow yLow yHigh yHigh], ...
            [0.98 0.88 0.60], ...
            'EdgeColor', 'none', ...
            'FaceAlpha', 0.25, ...
            'HandleVisibility', 'off');
    end
end
% --- Elevation line ---
plot(ax2, tVec, waterElev_m, 'b-', 'LineWidth', 1.8, ...
    'DisplayName', 'Simulated Water Elevation (m)');

% --- Outflow crest reference ---
yline(ax2, crestElev_m, 'r--', 'LineWidth', 1.4, ...
    'Label',                    sprintf('Outflow Crest: %.2f m', crestElev_m), ...
    'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment',   'bottom', ...
    'DisplayName',              'Outflow Crest');

% --- Dummy patches for legend ---
patch(ax2, NaN, NaN, [0.68 0.85 0.90], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Wet Season (May–Oct)');
patch(ax2, NaN, NaN, [0.98 0.88 0.60], 'FaceAlpha', 0.4, ...
    'EdgeColor', 'none', 'DisplayName', 'Dry Season (Nov–Apr)');

hold(ax2, 'off');
xlabel(ax2, 'Time');
ylabel(ax2, 'Water Surface Elevation (m)');
legend(ax2, 'Location', 'southoutside', 'Orientation', 'horizontal');
set(ax2, 'FontSize', 12);
grid(ax2, 'on');
%% Plot 3: Total Water Balance Summary Bar Chart
fig3 = figure('Name', 'Water Balance Summary', 'Color', 'w', 'Position', [100 100 900 520]);

% --- Compute totals ---
totIn1    = sum(flux.In1_vol);
totIn2    = sum(flux.In2_vol);
totRain   = sum(flux.Rain_vol);
totRunoff = sum(flux.Runoff);
totOut    = sum(flux.Out_vol);
totET     = sum(flux.ET_vol);
totSeep   = sum(flux.Seep_vol);

totalInflow  =  totIn1 + totIn2 + totRain + totRunoff;
totalOutflow =  totOut + totET  + totSeep;
netStorage   =  totalInflow - totalOutflow;

% --- Bar data: inflows positive, losses negative ---
values = [totRain, totRunoff, totIn1, totIn2, -totOut, -totET, -totSeep];
labels = {'Rain','Runoff','Inflow 1','Inflow 2','Outflow','ET','Seepage'};
colors = [0.29 0.60 0.85;   % Rain        - blue
          0.18 0.45 0.69;   % Runoff       - darker blue
          0.20 0.70 0.50;   % Inflow 1     - teal
          0.13 0.53 0.33;   % Inflow 2     - green
          0.85 0.33 0.29;   % Outflow      - red
          0.95 0.60 0.20;   % ET           - orange
          0.75 0.22 0.55];  % Seepage      - purple

ax = axes(fig3);
hold(ax, 'on');

for k = 1:numel(values)
    b = bar(ax, k, values(k), 0.65, 'FaceColor', colors(k,:), 'EdgeColor', 'none');
    % Label each bar with value
    ypos = values(k) + sign(values(k)) * max(abs(values)) * 0.015;
    text(ax, k, ypos, sprintf('%.0f m³', abs(values(k))), ...
        'HorizontalAlignment','center', 'FontSize', 8.5, 'FontWeight','bold');
end

% Net storage annotation
yline(ax, 0, 'k-', 'LineWidth', 0.8);
text(ax, numel(values) + 0.6, netStorage, ...
    sprintf('Net ΔStorage\n%.0f m³', netStorage), ...
    'HorizontalAlignment','left', 'FontSize', 8.5, 'Color', [0.3 0.3 0.3]);

% Total inflow / outflow reference lines
yline(ax,  totalInflow,  '--', 'Color',[0.2 0.5 0.8], 'LineWidth', 1.2, ...
    'Label', sprintf('Total In: %.0f m³', totalInflow),  'LabelHorizontalAlignment','left');
yline(ax, -totalOutflow, '--', 'Color',[0.8 0.2 0.2], 'LineWidth', 1.2, ...
    'Label', sprintf('Total Out: %.0f m³', totalOutflow),'LabelHorizontalAlignment','left');

% Formatting
set(ax, 'XTick', 1:numel(labels), 'XTickLabel', labels, ...
    'XTickLabelRotation', 0, 'FontSize', 12, 'Box', 'off');
ylabel(ax, 'Volume (m³)', 'FontSize', 14, 'FontWeight', 'bold');
title(ax, sprintf('Water Balance Summary | %s to %s', ...
    char(startDate,'MM/dd/yyyy'), char(endDate,'MM/dd/yyyy')));
grid(ax, 'on'); grid(ax, 'minor');
hold(ax, 'off');

%% Save figures
timestampStr = char(datetime('now','Format','yyyyMMdd_HHmmss'));
excelFile    = ['HydroBal_Output_'      intervalTag '_' timestampStr '.xlsx'];
stackFigFile = ['HydroBal_StackedFlux_' intervalTag '_' timestampStr '.png'];
depthFigFile = ['HydroBal_Depth_'       intervalTag '_' timestampStr '.png'];
wbalFigFile  = ['HydroBal_WaterBalance_' intervalTag '_' timestampStr '.png']; 

exportgraphics(fig1, stackFigFile, 'Resolution', 300);
exportgraphics(fig2, depthFigFile, 'Resolution', 300);
exportgraphics(fig3, wbalFigFile,  'Resolution', 300);   
%% Write to Excel
% Raw hourly model output
rawTable = timetable2table(resultsTT, 'ConvertRowTimes', true);
rawTable.Properties.VariableNames{1} = 'Time';

writetable(rawTable, excelFile, 'Sheet', 'Raw_Output');
writetable(resultsTable, excelFile, 'Sheet', 'Aggregated_Output');

% Add a simple summary sheet
summaryNames = {'Reporting Interval'; 'Start Time'; 'End Time';'Initial Elevation_ft'; 'Output Excel File'; ...
                'Stacked Plot File'; 'Depth Plot File'; 'Water Balance File'};
summaryVals  = {reportChoice; char(startDate,'MM/dd/yyyy HH:mm');char(endDate,'MM/dd/yyyy HH:mm'); elevation; excelFile; ...
                stackFigFile; depthFigFile; wbalFigFile};  
summaryTable = table(summaryNames, summaryVals, 'VariableNames', {'Item','Value'});
writetable(summaryTable, excelFile, 'Sheet', 'Summary');

%% Notify Completion
msg = sprintf(['Model completed successfully.\n\n' ...
               'Reporting interval: %s\n' ...
               'Excel output:       %s\n' ...
               'Stacked graph:      %s\n' ...
               'Depth graph:        %s\n' ...
               'Water Balance:      %s'], ...
               reportChoice, excelFile, stackFigFile, depthFigFile, wbalFigFile);

h = msgbox(msg, 'Model Complete');
set(h, 'WindowStyle', 'modal');
uiwait(h);

