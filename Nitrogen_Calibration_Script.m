%% Nitrogen_Calibration_Script.m
clear; clc;
[hydroFile, hydroPath] = uigetfile('*.xlsx', 'Select monthly hydrology output Excel file');
if isequal(hydroFile,0)
    error('No hydrology file selected. Operation canceled.');
end
hydroFile = fullfile(hydroPath, hydroFile);

[obsFile, obsPath] = uigetfile('*.xlsx', 'Select observed monthly nitrogen Excel file');
if isequal(obsFile,0)
    error('No observed nitrogen file selected. Operation canceled.');
end
obsFile = fullfile(obsPath, obsFile);

Nsim = 15000;   % number of parameter sets

% Parameter bounds
bounds.k_min         = [0.001, 0.008];
bounds.theta_min     = [1.01,  1.06];
bounds.k_set         = [0.04, 0.12];
bounds.k_nit         = [0.001, 0.015];
bounds.KDO_nit       = [0.5,   4.0];
bounds.theta_nit     = [1.01,  1.10];
bounds.k_den         = [0.20, 0.50];
bounds.KDO_den       = [0.2,   1.0];
bounds.theta_den     = [1.01,  1.10];
bounds.k_DNRA        = [0.1,   0.6];
bounds.k_upt_nh4     = [0.05, 0.20];
bounds.k_upt_no3     = [0.20,  0.50];
bounds.f_upt_ON      = [0.25,   0.65];

%% ---------------- MONTHLY MODEL TABLE ----------------
modelMonths = build_monthly_nitrogen_table(hydroFile, obsFile);

needVars = {'Storage_m3','In1_m3','In2_m3','Out_m3','Air_Temp', ...
            'In1_NH4','In1_NO3','In1_TKN', ...
            'In2_NH4','In2_NO3','In2_TKN', ...
            'Pond_NH4','Pond_NO3','Pond_TKN','Pond_DO'};

good = true(height(modelMonths),1);
for j = 1:numel(needVars)
    good = good & ~isnan(modelMonths.(needVars{j}));
end

modelMonths = modelMonths(good, :);

if height(modelMonths) < 6
    error('Too few monthly records with complete nitrogen data for calibration.');
end

fprintf('Monthly rows available for calibration: %d\n', height(modelMonths));
fprintf('Period: %s to %s\n', string(modelMonths.Month(1)), string(modelMonths.Month(end)));

%% ---------------- FULL-PERIOD CALIBRATION / EVALUATION ----------------
MM_cal  = modelMonths;
MM_eval = modelMonths;

fprintf('\nCalibration rows: %d\n', height(MM_cal));
fprintf('Evaluated rows:   %d\n', height(MM_eval));

%% ---------------- MONTE CARLO CALIBRATION ----------------
paramStore = nan(Nsim, 13);
scoreTotal = nan(Nsim, 1);

rmseNH4  = nan(Nsim, 1);   rmseNO3  = nan(Nsim, 1);
rmseTKN  = nan(Nsim, 1);   rmseON   = nan(Nsim, 1);

r2NH4    = nan(Nsim, 1);   r2NO3    = nan(Nsim, 1);
r2TKN    = nan(Nsim, 1);   r2ON     = nan(Nsim, 1);

biasNH4  = nan(Nsim, 1);   biasNO3  = nan(Nsim, 1);
biasTKN  = nan(Nsim, 1);   biasON   = nan(Nsim, 1);

pbiasNH4 = nan(Nsim, 1);   pbiasNO3 = nan(Nsim, 1);
pbiasTKN = nan(Nsim, 1);   pbiasON  = nan(Nsim, 1);

nseNH4   = nan(Nsim, 1);   nseNO3   = nan(Nsim, 1);
nseTKN   = nan(Nsim, 1);   nseON    = nan(Nsim, 1);

fprintf('\nRunning nitrogen calibration with %d parameter sets...\n', Nsim);

lhsSample = lhsdesign(Nsim, 13, "smooth","on","criterion","maximin");

for i = 1:Nsim
    p = map_lhs_to_nparams(lhsSample(i,:), bounds);

    try
        runResult = run_nitrogen_model(MM_cal, p);

        obsNH4 = MM_cal.Pond_NH4(:);
        obsNO3 = MM_cal.Pond_NO3(:);
        obsTKN = MM_cal.Pond_TKN(:);
        obsON  = max(obsTKN - obsNH4, 0);

        simNH4 = runResult.NH4_mgL(:);
        simNO3 = runResult.NO3_mgL(:);
        simTKN = runResult.TKN_mgL(:);
        simON  = runResult.ON_mgL(:);

        scoreIdx = 2:numel(obsNH4);

        obsNH4_s = obsNH4(scoreIdx);   simNH4_s = simNH4(scoreIdx);
        obsNO3_s = obsNO3(scoreIdx);   simNO3_s = simNO3(scoreIdx);
        obsTKN_s = obsTKN(scoreIdx);   simTKN_s = simTKN(scoreIdx);
        obsON_s  = obsON(scoreIdx);    simON_s  = simON(scoreIdx);

        [r2_nh4, rmse_nh4, nse_nh4, bias_nh4, pbias_nh4] = calc_metrics(obsNH4_s, simNH4_s);
        [r2_no3, rmse_no3, nse_no3, bias_no3, pbias_no3] = calc_metrics(obsNO3_s, simNO3_s);
        [r2_tkn, rmse_tkn, nse_tkn, bias_tkn, pbias_tkn] = calc_metrics(obsTKN_s, simTKN_s);
        [r2_on,  rmse_on,  nse_on,  bias_on,  pbias_on]  = calc_metrics(obsON_s,  simON_s);

        % Normalised RMSE components for composite score
        sNH4 = rmse_nh4 / max(mean(obsNH4_s,'omitnan'), 1e-6);
        sNO3 = rmse_no3 / max(mean(obsNO3_s,'omitnan'), 1e-6);
        sTKN = rmse_tkn / max(mean(obsTKN_s,'omitnan'), 1e-6);
        sON  = rmse_on  / max(mean(obsON_s, 'omitnan'), 1e-6);

        % Composite score – RMSE-based only
        totalScore = 0.50*sNH4 + 0.50*sNO3;

        paramStore(i,:) = [ ...
            p.k_min, p.theta_min, p.k_set, ...
            p.k_nit, p.KDO_nit,  p.theta_nit, ...
            p.k_den, p.KDO_den,  p.theta_den, ...
            p.k_DNRA,p.k_upt_nh4, p.k_upt_no3,p.f_upt_ON];

        scoreTotal(i) = totalScore;

        rmseNH4(i) = rmse_nh4;   rmseNO3(i) = rmse_no3;
        rmseTKN(i) = rmse_tkn;   rmseON(i)  = rmse_on;

        r2NH4(i) = r2_nh4;   r2NO3(i) = r2_no3;
        r2TKN(i) = r2_tkn;   r2ON(i)  = r2_on;

        biasNH4(i) = bias_nh4;   biasNO3(i) = bias_no3;
        biasTKN(i) = bias_tkn;   biasON(i)  = bias_on;

        pbiasNH4(i) = pbias_nh4;  pbiasNO3(i) = pbias_no3;
        pbiasTKN(i) = pbias_tkn;  pbiasON(i)  = pbias_on;

        nseNH4(i) = nse_nh4;   nseNO3(i) = nse_no3;
        nseTKN(i) = nse_tkn;   nseON(i)  = nse_on;

    catch ME
        fprintf('Run %d failed: %s\n', i, ME.message);
    end
end

%% ---------------- BUILD CALIBRATION TABLE ----------------
runResult = array2table( ...
    [paramStore scoreTotal ...
     rmseNH4 rmseNO3 rmseTKN rmseON ...
     r2NH4   r2NO3   r2TKN   r2ON   ...
     biasNH4 biasNO3 biasTKN biasON ...
     pbiasNH4 pbiasNO3 pbiasTKN pbiasON ...
     nseNH4  nseNO3  nseTKN  nseON], ...
    'VariableNames', { ...
     'k_min','theta_min','k_set', ...
     'k_nit','KDO_nit','theta_nit', ...
     'k_den','KDO_den','theta_den', ...
     'k_DNRA','k_upt_nh4','k_upt_no3','f_upt_ON' ...
     'Score', ...
     'RMSE_NH4','RMSE_NO3','RMSE_TKN','RMSE_ON', ...
     'R2_NH4',  'R2_NO3',  'R2_TKN',  'R2_ON',  ...
     'Bias_NH4','Bias_NO3','Bias_TKN','Bias_ON', ...
     'PBIAS_NH4','PBIAS_NO3','PBIAS_TKN','PBIAS_ON', ...
     'NSE_NH4', 'NSE_NO3', 'NSE_TKN', 'NSE_ON'});

% Clean + rank
runResult = runResult(~isnan(runResult.Score), :);
runResult = sortrows(runResult, 'Score', 'ascend');

if isempty(runResult)
    error('No successful nitrogen calibration runs.');
end

best = runResult(1,:);
fprintf('\nBest nitrogen calibration parameters:\n');
disp(best)

%% ---------------- MODEL EVALUATION ----------------
bestParams = table2struct(best);
bestParams = rmfield(bestParams, { ...
    'Score', ...
    'RMSE_NH4','RMSE_NO3','RMSE_TKN','RMSE_ON', ...
    'R2_NH4',  'R2_NO3',  'R2_TKN',  'R2_ON',  ...
    'Bias_NH4','Bias_NO3','Bias_TKN','Bias_ON', ...
    'PBIAS_NH4','PBIAS_NO3','PBIAS_TKN','PBIAS_ON', ...
    'NSE_NH4', 'NSE_NO3', 'NSE_TKN', 'NSE_ON'});

resEval = run_nitrogen_model(MM_eval, bestParams);

Obs_ON_Eval = max(MM_eval.Pond_TKN - MM_eval.Pond_NH4, 0);
evalIdx = 2:height(MM_eval);

[Eval_R2_NH4, Eval_RMSE_NH4, Eval_NSE_NH4, Eval_Bias_NH4, Eval_PBIAS_NH4] = ...
    calc_metrics(MM_eval.Pond_NH4(evalIdx), resEval.NH4_mgL(evalIdx));

[Eval_R2_NO3, Eval_RMSE_NO3, Eval_NSE_NO3, Eval_Bias_NO3, Eval_PBIAS_NO3] = ...
    calc_metrics(MM_eval.Pond_NO3(evalIdx), resEval.NO3_mgL(evalIdx));

[Eval_R2_TKN, Eval_RMSE_TKN, Eval_NSE_TKN, Eval_Bias_TKN, Eval_PBIAS_TKN] = ...
    calc_metrics(MM_eval.Pond_TKN(evalIdx), resEval.TKN_mgL(evalIdx));

[Eval_R2_ON, Eval_RMSE_ON, Eval_NSE_ON, Eval_Bias_ON, Eval_PBIAS_ON] = ...
    calc_metrics(Obs_ON_Eval(evalIdx), resEval.ON_mgL(evalIdx));

fprintf('\nEvaluation metrics:\n');
fprintf('NH4 | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    Eval_R2_NH4, Eval_RMSE_NH4, Eval_Bias_NH4, Eval_PBIAS_NH4, Eval_NSE_NH4);
fprintf('NO3 | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    Eval_R2_NO3, Eval_RMSE_NO3, Eval_Bias_NO3, Eval_PBIAS_NO3, Eval_NSE_NO3);
fprintf('TKN | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    Eval_R2_TKN, Eval_RMSE_TKN, Eval_Bias_TKN, Eval_PBIAS_TKN, Eval_NSE_TKN);
fprintf('ON  | R^2 = %.4f | RMSE = %.4f mg/L | Bias = %.4f | PBIAS = %.2f%% | NSE = %.4f\n', ...
    Eval_R2_ON,  Eval_RMSE_ON,  Eval_Bias_ON,  Eval_PBIAS_ON,  Eval_NSE_ON);

diagnosticEval = table( ...
    MM_eval.Month, MM_eval.Runoff_m3, MM_eval.Storage_m3, ...
    MM_eval.Pond_TKN, resEval.TKN_mgL, ...
    Obs_ON_Eval,      resEval.ON_mgL, ...
    'VariableNames', {'Month','Runoff_m3','Storage_m3', ...
                      'Obs_TKN','Sim_TKN','Obs_ON','Sim_ON'});
disp(diagnosticEval)

%% ---------------- SAVE RESULTS ----------------
results.bestParams          = bestParams;
results.bestCalibrationRow  = best;
results.calibrationTable    = runResult;
results.MM_cal              = MM_cal;
results.MM_eval             = MM_eval;
results.resEval             = resEval;

save('Nitrogen_calibration_results.mat', 'results');
writetable(runResult, 'Nitrogen_calibration_ranked.csv');

%% ---------------- BOX PLOTS: Observed vs Simulated Distributions ----------------
vars      = {'NH4-N',  'NO3-N',  'TKN',  'ON'};
varLabels = {'NH4-N (mg/L)', 'NO3-N (mg/L)', 'TKN (mg/L)', 'ON (mg/L)'};
boxColors = [0.15 0.15 0.15;    % Obs Shallow – near black
             0.65 0.10 0.10;    % Obs Deep    – dark red
             0.10 0.40 0.75];   % Simulated   – blue

figure('Name','Calibration – Observed vs Simulated Distributions', ...
    'Color','w','Units','normalized','Position',[0.05 0.1 0.55 0.75]);
tiledlayout(2, 2, 'Padding','compact', 'TileSpacing','compact');

for v = 1:4
    switch vars{v}
        case 'NH4-N'
            shallowVals = MM_eval.Shallow_NH4(evalIdx);
            deepVals    = MM_eval.Deep_NH4(evalIdx);
            simVals     = resEval.NH4_mgL(evalIdx);
        case 'NO3-N'
            shallowVals = MM_eval.Shallow_NO3(evalIdx);
            deepVals    = MM_eval.Deep_NO3(evalIdx);
            simVals     = resEval.NO3_mgL(evalIdx);
        case 'TKN'
            shallowVals = MM_eval.Shallow_TKN(evalIdx);
            deepVals    = MM_eval.Deep_TKN(evalIdx);
            simVals     = resEval.TKN_mgL(evalIdx);
        case 'ON'
            shallowVals = MM_eval.Shallow_ON(evalIdx);
            deepVals    = MM_eval.Deep_ON(evalIdx);
            simVals     = resEval.ON_mgL(evalIdx);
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

sgtitle('Calibration: Observed (Shallow / Deep) vs Simulated – Best Run', ...
    'FontSize', 13, 'FontWeight', 'bold');

%% ---------------- BOX PLOTS: Ensemble Spread (Top 10% Runs) ----------------
topN_ens = min(height(runResult), max(30, round(0.10 * height(runResult))));
fprintf('\nGenerating ensemble box plots from top %d runs...\n', topN_ens);

nMonths = height(MM_eval);
ensNH4  = nan(nMonths, topN_ens);
ensNO3  = nan(nMonths, topN_ens);
ensTKN  = nan(nMonths, topN_ens);
ensON   = nan(nMonths, topN_ens);

pFieldNames = {'k_min','theta_min','k_set','k_nit','KDO_nit','theta_nit', ...
               'k_den','KDO_den','theta_den','k_DNRA','k_upt_nh4','k_upt_no3','f_upt_ON'};

for ii = 1:topN_ens
    pEns = struct();
    for ff = 1:numel(pFieldNames)
        pEns.(pFieldNames{ff}) = runResult.(pFieldNames{ff})(ii);
    end
    try
        rEns         = run_nitrogen_model(MM_eval, pEns);
        ensNH4(:,ii) = rEns.NH4_mgL;
        ensNO3(:,ii) = rEns.NO3_mgL;
        ensTKN(:,ii) = rEns.TKN_mgL;
        ensON(:,ii)  = rEns.ON_mgL;
    catch
    end
end

monthTicks  = cellstr(datestr(MM_eval.Month(evalIdx), 'mmm-yy'));
ensVarData  = {ensNH4,         ensNO3,         ensTKN,         ensON};
ensShallowV = {'Shallow_NH4',  'Shallow_NO3',  'Shallow_TKN',  'Shallow_ON'};
ensDeepV    = {'Deep_NH4',     'Deep_NO3',     'Deep_TKN',     'Deep_ON'};

for v = 1:4
    figure('Name', sprintf('Ensemble Box Plot – %s', vars{v}), ...
        'Color','w','Units','normalized','Position',[0.05 0.1 0.75 0.45]);

    ensMat = ensVarData{v}(evalIdx, :);
    ensMat = ensMat(:, ~all(isnan(ensMat), 1));

    boxplot(ensMat', ...
        'Labels',  monthTicks, ...
        'Symbol',  'r+', ...
        'Colors',  [0.10 0.40 0.75], ...
        'Widths',  0.55, ...
        'Whisker', 1.5);
    hold on;

    xPos = 1:numel(monthTicks);
    plot(xPos, MM_eval.(ensShallowV{v})(evalIdx), 'ks', ...
        'MarkerSize', 7, 'MarkerFaceColor', 'k', 'LineStyle', 'none');
    plot(xPos, MM_eval.(ensDeepV{v})(evalIdx), 'r^', ...
        'MarkerSize', 7, 'MarkerFaceColor', [0.65 0.10 0.10], 'LineStyle', 'none');

    hold off;
    xtickangle(40);
    ylabel(varLabels{v});
    legend('Obs Shallow (Sp3)', 'Obs Deep (Sp5)', 'Location','best', 'FontSize', 9);
    title(sprintf('%s – Ensemble Spread (Top %d Runs) vs Observed', vars{v}, topN_ens), ...
        'FontSize', 12);
    grid on;
    set(gca, 'FontSize', 10);
end

%% ---------------- SCATTER PLOTS: Observed vs Simulated ----------------
obsData  = {MM_eval.Pond_NH4(evalIdx), MM_eval.Pond_NO3(evalIdx), ...
            MM_eval.Pond_TKN(evalIdx), Obs_ON_Eval(evalIdx)};
simData  = {resEval.NH4_mgL(evalIdx), resEval.NO3_mgL(evalIdx), ...
            resEval.TKN_mgL(evalIdx), resEval.ON_mgL(evalIdx)};
R2list   = [Eval_R2_NH4,   Eval_R2_NO3,   Eval_R2_TKN,   Eval_R2_ON];
RMSElist = [Eval_RMSE_NH4, Eval_RMSE_NO3, Eval_RMSE_TKN, Eval_RMSE_ON];
PBlist   = [Eval_PBIAS_NH4,Eval_PBIAS_NO3,Eval_PBIAS_TKN,Eval_PBIAS_ON];

figure('Name','Calibration – Scatter Plots', ...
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

sgtitle('Calibration: Observed vs Simulated – Scatter Plots', ...
    'FontSize', 13, 'FontWeight', 'bold');

fprintf('\nPlots complete.\n');

%% ---------------- EXPORT RESULTS TO EXCEL ----------------
timestamp  = datestr(now,'yyyymmdd_HHMMSS');
outputFile = ['Nitrogen_Calibration_Output_' timestamp '.xlsx'];

writetable(runResult,        outputFile, 'Sheet', 'Calibration_Ranked');
writetable(struct2table(bestParams), outputFile, 'Sheet', 'Best_Parameters');
writetable(MM_cal,           outputFile, 'Sheet', 'Calibration_Data');
writetable(MM_eval,          outputFile, 'Sheet', 'Evaluation_Data');

resValTable = table( ...
    resEval.Month(:), ...
    resEval.NH4_mgL(:), resEval.NO3_mgL(:), ...
    resEval.ON_mgL(:),  resEval.TKN_mgL(:), ...
    resEval.DIN_mgL(:), resEval.TN_mgL(:), ...
    'VariableNames', {'Month','NH4_mgL','NO3_mgL','ON_mgL','TKN_mgL','DIN_mgL','TN_mgL'});
writetable(resValTable, outputFile, 'Sheet', 'Evaluation_Results');

processDiagnosticsTable = table( ...
    resEval.Month(:), ...
    resEval.Lin_NH4_kg(:),    resEval.Lin_NO3_kg(:),    resEval.Lin_ON_kg(:), ...
    resEval.Lout_NH4_kg(:),   resEval.Lout_NO3_kg(:),   resEval.Lout_ON_kg(:), ...
    resEval.Rmin_kg(:),       resEval.Rnit_kg(:),        resEval.Rden_kg(:), ...
    resEval.R_DNRA_kg(:),    resEval.RuptNH4_kg(:),    resEval.RuptNO3_kg(:), ...
    resEval.Rsettle_kg(:), ...
    'VariableNames', {'Month', ...
    'Lin_NH4_kg','Lin_NO3_kg','Lin_ON_kg', ...
    'Lout_NH4_kg','Lout_NO3_kg','Lout_ON_kg', ...
    'Rmin_kg','Rnit_kg','Rden_kg', ...
    'R_DNRA_kg','RuptNH4_kg','RuptNO3_kg','Rsettle_kg'});

processDiagnosticsTable.Net_NH4_kg = ...
    processDiagnosticsTable.Lin_NH4_kg  - processDiagnosticsTable.Lout_NH4_kg + ...
    processDiagnosticsTable.Rmin_kg     - processDiagnosticsTable.Rnit_kg     - ...
    processDiagnosticsTable.RuptNH4_kg + processDiagnosticsTable.R_DNRA_kg;

processDiagnosticsTable.Net_NO3_kg = ...
    processDiagnosticsTable.Lin_NO3_kg  - processDiagnosticsTable.Lout_NO3_kg + ...
    processDiagnosticsTable.Rnit_kg     - processDiagnosticsTable.Rden_kg     - ...
    processDiagnosticsTable.RuptNO3_kg -processDiagnosticsTable.R_DNRA_kg;

processDiagnosticsTable.Net_ON_kg = ...
    processDiagnosticsTable.Lin_ON_kg   - processDiagnosticsTable.Lout_ON_kg  - ...
    processDiagnosticsTable.Rmin_kg     + ...
    bestParams.f_upt_ON .* (processDiagnosticsTable.RuptNH4_kg + processDiagnosticsTable.RuptNO3_kg) - ...
    processDiagnosticsTable.Rsettle_kg ;

processDiagnosticsTable.Uptake_ReturnedToON_kg = ...
    bestParams.f_upt_ON .* ...
    (processDiagnosticsTable.RuptNH4_kg + processDiagnosticsTable.RuptNO3_kg);

processDiagnosticsTable.Uptake_Removed_kg = ...
    (1 - bestParams.f_upt_ON) .* ...
    (processDiagnosticsTable.RuptNH4_kg + processDiagnosticsTable.RuptNO3_kg);

writetable(processDiagnosticsTable, outputFile, 'Sheet', 'Process_Diagnostics');

comparisonTable = table( ...
    MM_eval.Month, ...
    MM_eval.Pond_NH4, resEval.NH4_mgL, ...
    MM_eval.Pond_NO3, resEval.NO3_mgL, ...
    MM_eval.Pond_TKN, resEval.TKN_mgL, ...
    (MM_eval.Pond_TKN - MM_eval.Pond_NH4), resEval.ON_mgL, ...
    'VariableNames', {'Month', ...
                      'Obs_NH4','Sim_NH4', ...
                      'Obs_NO3','Sim_NO3', ...
                      'Obs_TKN','Sim_TKN', ...
                      'Obs_ON', 'Sim_ON'});
writetable(comparisonTable, outputFile, 'Sheet', 'Evaluation_Performance');

fprintf('\nCalibration results exported to: %s\n', outputFile);

%% ---------------- GSA TABLE ----------------
resGSA_N = array2table( ...
    [paramStore scoreTotal ...
     rmseNH4 rmseNO3 rmseTKN rmseON ...
     r2NH4   r2NO3   r2TKN   r2ON   ...
     biasNH4 biasNO3 biasTKN biasON ...
     pbiasNH4 pbiasNO3 pbiasTKN pbiasON ...
     nseNH4  nseNO3  nseTKN  nseON], ...
    'VariableNames', runResult.Properties.VariableNames);

resGSA_N = resGSA_N(~isnan(resGSA_N.Score), :);

%% ---------------- PARAMETER SENSITIVITY ----------------
nitrogenParams = {'k_min','theta_min','k_set', ...
                  'k_nit','KDO_nit','theta_nit', ...
                  'k_den','KDO_den','theta_den', ...
                  'k_DNRA','k_upt_nh4','k_upt_no3','f_upt_ON'};

%% Calibration screening — combined per-species figures (one window each)
metricNames_N = {'RMSE_NH4','RMSE_NO3','RMSE_TKN','RMSE_ON'};

sensRho_Cal = sensitivity_tornado_grid(runResult, nitrogenParams, metricNames_N, 'Nitrogen_CalScreen');
sensitivity_box_grid(runResult, nitrogenParams, metricNames_N, 'Nitrogen_CalScreen', 0.10);

%% GSA (full unbiased LHS sample) — combined per-species figures
sensRho_GSA = sensitivity_tornado_grid(resGSA_N, nitrogenParams, metricNames_N, 'Nitrogen_GSA');
sensitivity_box_grid(resGSA_N, nitrogenParams, metricNames_N, 'Nitrogen_GSA', 0.10);

%% ================= LOCAL FUNCTIONS =================

function p = map_lhs_to_nparams(u, bounds)
    p.k_min         = bounds.k_min(1)         + u(1)  * (bounds.k_min(2)         - bounds.k_min(1));
    p.theta_min     = bounds.theta_min(1)     + u(2)  * (bounds.theta_min(2)     - bounds.theta_min(1));
    p.k_set         = bounds.k_set(1)         + u(3)  * (bounds.k_set(2)         - bounds.k_set(1));
    p.k_nit         = bounds.k_nit(1)         + u(4)  * (bounds.k_nit(2)         - bounds.k_nit(1));
    p.KDO_nit       = bounds.KDO_nit(1)       + u(5)  * (bounds.KDO_nit(2)       - bounds.KDO_nit(1));
    p.theta_nit     = bounds.theta_nit(1)     + u(6)  * (bounds.theta_nit(2)     - bounds.theta_nit(1));
    p.k_den         = bounds.k_den(1)         + u(7)  * (bounds.k_den(2)         - bounds.k_den(1));
    p.KDO_den       = bounds.KDO_den(1)       + u(8)  * (bounds.KDO_den(2)       - bounds.KDO_den(1));
    p.theta_den     = bounds.theta_den(1)     + u(9)  * (bounds.theta_den(2)     - bounds.theta_den(1));
    p.k_DNRA        = bounds.k_DNRA(1)        + u(10) * (bounds.k_DNRA(2)        - bounds.k_DNRA(1));
    p.k_upt_nh4     = bounds.k_upt_nh4(1)     + u(11) * (bounds.k_upt_nh4(2)     - bounds.k_upt_nh4(1));
    p.k_upt_no3     = bounds.k_upt_no3(1)     + u(12) * (bounds.k_upt_no3(2)     - bounds.k_upt_no3(1));
    p.f_upt_ON      = bounds.f_upt_ON(1)      + u(13) * (bounds.f_upt_ON(2)      - bounds.f_upt_ON(1));
end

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

    Bias = mean(sim - obs);

    if sum(obs) ~= 0
        PBIAS = 100 * sum(sim - obs) / sum(obs);
    else
        PBIAS = NaN;
    end
end

function modelMonths = build_monthly_nitrogen_table(hydroFile, obsFile)

    hydroData = readtable(hydroFile, 'Sheet','Aggregated_Output','VariableNamingRule','preserve');

    if ~isdatetime(hydroData.Time)
    hydroData.Time = datetime(hydroData.Time);
    end

% --- Detect timestep and aggregate if hourly ---
dt_days = days(median(diff(hydroData.Time)));

if dt_days < 0.1
    % Hourly input — aggregate to monthly
    fprintf('Hourly hydrology detected in calibration — aggregating to monthly...\n');

    hydroTT = timetable(hydroData.Time, ...
        hydroData.Storage_m3, hydroData.In1_m3, hydroData.In2_m3, ...
        hydroData.Out_m3,     hydroData.Runoff_m3, hydroData.Air_Temp, ...
        hydroData.Depth_m,    hydroData.Rain_m3,...
        'VariableNames', {'Storage_m3','In1_m3','In2_m3', ...
                          'Out_m3','Runoff_m3','Air_Temp', 'Depth_m','Rain_m3'});

    meanTT = retime(hydroTT(:, {'Storage_m3','Air_Temp','Depth_m'}), 'monthly', 'mean');
    sumTT  = retime(hydroTT(:, {'In1_m3','In2_m3','Out_m3','Runoff_m3','Rain_m3'}), ...
                    'monthly', 'sum');

    hydroMonthlyTT = synchronize(meanTT, sumTT);
    hydroData      = timetable2table(hydroMonthlyTT, 'ConvertRowTimes', true);
    hydroData.Properties.VariableNames{1} = 'Time';

elseif dt_days > 20 && dt_days < 40
    fprintf('Monthly hydrology detected in calibration — using directly.\n');
else
    error('Unexpected hydrology timestep: %.1f days. Expected hourly or monthly.', dt_days);
end

hydroData.Month = dateshift(hydroData.Time, 'start', 'month');

    obsData = readtable(obsFile, 'VariableNamingRule', 'preserve');
    obsData.Properties.VariableNames = { ...
        'SamplingMonth','Year','Season','SampleLocation', ...
        'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'};

    monthStrings = strcat(string(obsData.SamplingMonth), " 1 ", string(obsData.Year));
    obsData.Month = NaT(height(obsData),1);

    for ii = 1:height(obsData)
        try
            obsData.Month(ii) = datetime(monthStrings(ii), 'InputFormat','MMMM d yyyy','Locale','en_US');
        catch
            obsData.Month(ii) = datetime(monthStrings(ii), 'InputFormat','MMM d yyyy','Locale','en_US');
        end
    end

    if any(isnat(obsData.Month))
        disp(obsData(isnat(obsData.Month), {'SamplingMonth','Year','SampleLocation'}))
        error('Some observation months could not be parsed.');
    end

    obsMonthly = groupsummary(obsData, {'Month','SampleLocation'}, 'mean', ...
        {'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'});
    obsMonthly.Properties.VariableNames = strrep(obsMonthly.Properties.VariableNames,'mean_','');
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

    InPond = outerjoin(pondA, pondB, 'Keys','Month','MergeKeys',true,'Type','full');

    pvars = {'NH4-N','NO3-N','TKN','DON','pH','DO','TempC','EC'};
    for i = 1:numel(pvars)
        a = "A_" + pvars{i};
        b = "B_" + pvars{i};
        InPond.(pvars{i}) = mean([InPond.(a), InPond.(b)], 2, 'omitnan');
    end
    InPond = InPond(:, [{'Month'}, pvars]);

    modelMonths = hydroData(:, {'Month','Storage_m3','In1_m3','In2_m3','Out_m3','Runoff_m3','Air_Temp','Depth_m','Rain_m3'});

    modelMonths = outerjoin(modelMonths, Inlet1(:,{'Month','NH4-N','NO3-N','TKN'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-2:end) = {'In1_NH4','In1_NO3','In1_TKN'};

    modelMonths = outerjoin(modelMonths, Inlet2(:,{'Month','NH4-N','NO3-N','TKN'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-2:end) = {'In2_NH4','In2_NO3','In2_TKN'};

    modelMonths = outerjoin(modelMonths, InPond(:,{'Month','NH4-N','NO3-N','TKN','DO','TempC'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-4:end) = {'Pond_NH4','Pond_NO3','Pond_TKN','Pond_DO','Pond_TempC'};

    modelMonths = outerjoin(modelMonths, Shallow_Pond(:,{'Month','NH4-N','NO3-N','TKN','DO','TempC'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-4:end) = ...
        {'Shallow_NH4','Shallow_NO3','Shallow_TKN','Shallow_DO','Shallow_TempC'};

    modelMonths = outerjoin(modelMonths, Deep_Pond(:,{'Month','NH4-N','NO3-N','TKN','DO','TempC'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-4:end) = ...
        {'Deep_NH4','Deep_NO3','Deep_TKN','Deep_DO','Deep_TempC'};

    modelMonths = outerjoin(modelMonths, Outlet(:,{'Month','NH4-N','NO3-N','TKN'}), ...
        'Keys','Month','MergeKeys',true,'Type','left');
    modelMonths.Properties.VariableNames(end-2:end) = {'Out_NH4_obs','Out_NO3_obs','Out_TKN_obs'};

    modelMonths = sortrows(modelMonths, 'Month');

    modelMonths.Shallow_ON = modelMonths.Shallow_TKN - modelMonths.Shallow_NH4;
    modelMonths.Shallow_ON(modelMonths.Shallow_ON < 0) = 0;

    modelMonths.Deep_ON = modelMonths.Deep_TKN - modelMonths.Deep_NH4;
    modelMonths.Deep_ON(modelMonths.Deep_ON < 0) = 0;
end