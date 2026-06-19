%% GSA_Sobol_Coupled.m
% Coupled Sobol' Variance-Based GSA — HydroBal + Nitrogen Model
%
% PURPOSE:
%   Applies Sobol' variance decomposition to all 23 coupled model
%   parameters (10 hydrological + 13 nitrogen) simultaneously, following
%   Tarabih et al. (2023). HydroBal runs at hourly resolution, outputs are
%   aggregated monthly inside coupled_wrapper, and the nitrogen model runs
%   at each sample point. All data loading is handled automatically by
%   coupled_wrapper on its first call (persistent cache).
%
% SAMPLE SIZE GUIDANCE:
%   Total evaluations = N_base * (p + 2) = N_base * 25 for p = 23.
%   N_base = 1000  ->  25,000 evaluations  (recommended minimum)
%   N_base = 2000  ->  50,000 evaluations  (comparable to Tarabih et al.)
%   N_base = 4096  ->  102,400 evaluations (full LOONE-equivalent coverage)
%   Check reliability: if 95% CI half-width > 0.05 on top ST values,
%   increase N_base before reporting final indices.
%
%   PARALLELISATION: A, B, and AB_i evaluations are independent.
%   Replace for-loops with parfor if Parallel Computing Toolbox available.
%
% ESTIMATOR:
%   Jansen (1999) / Saltelli et al. (2010) formulas for S1 and ST.
%
% REFERENCES:
%   Sobol' (1993) Math. Comput. Simul. 55:271-280
%   Saltelli et al. (2010) Comput. Phys. Commun. 181:259-270
%   Jansen (1999) Comput. Phys. Commun. 117:35-43
%   Tarabih et al. (2023) Environ. Model. Softw. 160:105603
%
% DEPENDENT FUNCTIONS:
%   coupled_wrapper.m  /  HydroBal.m  /  run_nitrogen_model.m
%   (coupled_wrapper loads Weather.xlsx, Countywaterlevel.xlsx, and
%    the nitrogen observation Excel automatically on first call)
% =========================================================================

clear; clc;

%% ========================= USER SETTINGS ================================

N_base   = 2000;   % Base sample size (see guidance above)
n_boot   = 500;    % Bootstrap resamples for 95% CI
rng_seed = 42;

%% ========================= PARAMETER DEFINITIONS ========================
% All entries now have explicit commas — MATLAB string concatenation
% occurs when a comma is missing before a line-continuation (...),
% collapsing two names into one and reducing numel(paramNames).

paramNames = { ...
    'Ks',       'psi_f',  'dtheta',     'CN',        'Bk', ...
    'lambda',   'c_b',      'B2_min',    'B2_max',   'K_base', ...
    'k_min',    'theta_min','k_set', ...
    'k_nit',    'KDO_nit',  'theta_nit', ...
    'k_den',    'KDO_den',  'theta_den', 'k_DNRA', ...
    'k_upt_nh4','k_upt_no3','f_upt_ON'};


paramGroups = [ ...
    repmat({'Hydrological'}, 1, 10), ...
    repmat({'Nitrogen'},     1, 13)];

%   Parameter      [lower,  upper]    Notes
bounds = [ ...
    0.0005, 0.002;  ...  % Ks        [m/hr] log-scaled
    0.05,   0.50;   ...  % psi_f    [m]
    0.10,   0.30;   ...  % dtheta   [-]
    65,     95;     ...  % CN        [-]
    0.08,   0.15;   ...  % Bk        inflow 2 coefficient
    0.70,   0.90;   ...  % lambda    baseline recession
    70,     150;    ...  % c_b       [cm per unit antecedent rainfall]
    1211,   1218;   ...  % B2_min    [cm]  
    1320,   1335;   ...  % B2_max    [cm] 
    0.001,  0.20;   ...  % K_base    [m^3/s/m] )
    0.001,  0.008;  ...  % k_min     [1/day]
    1.01,   1.06;   ...  % theta_min [-]
    0.001,   0.12;   ... % k_set     [1/day]  VERIFY: calibrated ~0.0036
    0.001,  0.015;  ...  % k_nit     [1/day]
    0.50,   4.00;   ...  % KDO_nit   [mg/L]
    1.01,   1.10;   ...  % theta_nit [-]
    0.20,   0.50;   ...  % k_den     [1/day]
    0.20,   1.00;   ...  % KDO_den   [mg/L]
    1.01,   1.10;   ...  % theta_den [-]
    0.01,   0.60;   ...  % k_DNRA    [1/day] 
    0.001,   0.20;   ...  % k_upt_nh4 [1/day]  
    0.01,   0.50;   ...  % k_upt_no3 [1/day]  
    0.25,   0.65];       % f_upt_ON  [-]

% FIX 2: scaleType must have exactly p = 23 elements.
%         'log' for Ks only; 'linear' for remaining 22.
scaleType = [{'log'}, repmat({'linear'}, 1, 22)];

p = numel(paramNames);   % 23 — verified below
assert(p == 23, 'paramNames count is %d, expected 23.', p);
assert(size(bounds,1) == p, 'bounds rows (%d) != p (%d)', size(bounds,1), p);
assert(numel(scaleType) == p, 'scaleType length (%d) != p (%d)', numel(scaleType), p);
assert(numel(paramGroups) == p, 'paramGroups length (%d) != p (%d)', numel(paramGroups), p);
fprintf('Parameter definitions verified: p = %d\n', p);

%% ========================= LOAD FIXED DATA ==============================
fixedData = [];   % triggers self-loading in coupled_wrapper on first call

fprintf('Fixed data will be loaded automatically by coupled_wrapper.\n');

%% ========================= SOBOL' SAMPLE DESIGN =========================

rng(rng_seed);
total_evals = N_base * (p + 2);

fprintf('\n=== Sobol'' GSA Configuration ===\n');
fprintf('Parameters:        %d (11 hydrological + 13 nitrogen)\n', p);
fprintf('Base sample size:  N = %d\n', N_base);
fprintf('Total evaluations: %d  [N * (p+2) = %d * %d]\n', ...
    total_evals, N_base, p+2);
fprintf('Compare: Tarabih et al. (2023) used ~57,344 for 9-12 parameters.\n\n');

try
    hs     = haltonset(2*p, 'Skip', 1, 'Leap', 0);
    hs     = scramble(hs, 'RR2');
    raw    = net(hs, N_base);
    A_norm = raw(:, 1:p);
    B_norm = raw(:, p+1:end);
    fprintf('Sampling: scrambled Halton quasi-random sequence.\n');
catch
    A_norm = rand(N_base, p);
    B_norm = rand(N_base, p);
    fprintf('Sampling: pseudo-random (haltonset unavailable).\n');
end

A_phys = norm_to_physical(A_norm, bounds, scaleType);
B_phys = norm_to_physical(B_norm, bounds, scaleType);

%% ========================= RUN MODEL EVALUATIONS ========================

n_outputs   = 5;
outputNames = {'Composite','NH4','NO3','TKN','ON'};

Y_A  = nan(N_base, n_outputs);
Y_B  = nan(N_base, n_outputs);
Y_AB = nan(N_base, p, n_outputs);

tStart     = tic;
eval_count = 0;

% --- A matrix ---
fprintf('Evaluating A matrix (%d points)...\n', N_base);
for n = 1:N_base
    [yc, ys]  = coupled_wrapper(A_phys(n,:), fixedData);
    Y_A(n,:)  = [yc, ys.RMSE_NH4, ys.RMSE_NO3, ys.RMSE_TKN, ys.RMSE_ON];
    eval_count = eval_count + 1;
    if mod(eval_count, 200) == 0
        fprintf('  [%5.1f%%]  %d / %d  |  %.1f min\n', ...
            100*eval_count/total_evals, eval_count, total_evals, toc(tStart)/60);
    end
end

% --- B matrix ---
fprintf('Evaluating B matrix (%d points)...\n', N_base);
for n = 1:N_base
    [yc, ys]  = coupled_wrapper(B_phys(n,:), fixedData);
    Y_B(n,:)  = [yc, ys.RMSE_NH4, ys.RMSE_NO3, ys.RMSE_TKN, ys.RMSE_ON];
    eval_count = eval_count + 1;
    if mod(eval_count, 200) == 0
        fprintf('  [%5.1f%%]  %d / %d  |  %.1f min\n', ...
            100*eval_count/total_evals, eval_count, total_evals, toc(tStart)/60);
    end
end

% --- AB_i matrices (one per parameter) ---
fprintf('Evaluating %d AB matrices (%d points each)...\n', p, N_base);
for i = 1:p
    fprintf('  AB_%02d/%d  (%s)...\n', i, p, paramNames{i});
    AB_norm_i      = A_norm;
    AB_norm_i(:,i) = B_norm(:,i);
    AB_phys_i      = norm_to_physical(AB_norm_i, bounds, scaleType);

    for n = 1:N_base
        [yc, ys]    = coupled_wrapper(AB_phys_i(n,:), fixedData);
        Y_AB(n,i,:) = [yc, ys.RMSE_NH4, ys.RMSE_NO3, ys.RMSE_TKN, ys.RMSE_ON];
        eval_count  = eval_count + 1;
        if mod(eval_count, 200) == 0
            fprintf('  [%5.1f%%]  %d / %d  |  %.1f min\n', ...
                100*eval_count/total_evals, eval_count, total_evals, toc(tStart)/60);
        end
    end
end

fprintf('\nAll evaluations complete. Total: %.2f min\n', toc(tStart)/60);

% NaN audit
nan_A = sum(isnan(Y_A(:,1)));
nan_B = sum(isnan(Y_B(:,1)));
fprintf('NaN runs — A: %d/%d  B: %d/%d  (%.1f%% failure rate)\n', ...
    nan_A, N_base, nan_B, N_base, 100*(nan_A+nan_B)/(2*N_base));
if (nan_A + nan_B) / (2*N_base) > 0.10
    warning('Failure rate > 10%%. Check coupled_wrapper debug output.');
end

%% ========================= INTERMEDIATE SAVE ============================
% Saves raw evaluation results immediately after the expensive model runs.
% If anything in post-processing fails, reload this file and run from the
% COMPUTE SOBOL' INDICES section onwards — no need to re-run evaluations.
timestamp_raw = char(datetime('now','Format','yyyyMMdd_HHmmss'));
save(['GSA_Sobol_RAW_' timestamp_raw '.mat'], ...
    'Y_A','Y_B','Y_AB','A_norm','B_norm','A_phys','B_phys', ...
    'paramNames','paramGroups','bounds','scaleType','N_base','total_evals');
fprintf('Raw results saved: GSA_Sobol_RAW_%s.mat\n', timestamp_raw);
fprintf('(Reload this .mat file to rerun post-processing without re-evaluating.)\n\n');


%% ========================= COMPUTE SOBOL' INDICES =======================
% Jansen (1999) / Saltelli et al. (2010):
%   S1_i = 1 - Var(Y_B - Y_AB_i) / (2 * Var_Y)
%   ST_i =     Var(Y_A - Y_AB_i) / (2 * Var_Y)

S1 = nan(p, n_outputs);
ST = nan(p, n_outputs);

for k = 1:n_outputs
    ya = Y_A(:,k);  yb = Y_B(:,k);
    good  = ~isnan(ya) & ~isnan(yb);
    if sum(good) < 20, continue; end
    Var_Y = var([ya(good); yb(good)], 0);
    if Var_Y < 1e-12, continue; end

    for i = 1:p
        yab_i = Y_AB(:,i,k);
        d1    = yb - yab_i;  g1 = ~isnan(d1);
        d2    = ya - yab_i;  g2 = ~isnan(d2);
        if sum(g1) >= 10
            S1(i,k) = max(0, min(1, 1 - var(d1(g1))/(2*Var_Y)));
        end
        if sum(g2) >= 10
            ST(i,k) = max(0, min(1,     var(d2(g2))/(2*Var_Y)));
        end
    end
end

%% ========================= BOOTSTRAP 95% CI ============================

fprintf('\nBootstrapping CIs (%d resamples)...\n', n_boot);
rng(rng_seed + 1);
S1_CI = nan(p, n_outputs, 2);
ST_CI = nan(p, n_outputs, 2);

for k = 1:n_outputs
    ya = Y_A(:,k);  yb = Y_B(:,k);
    good = find(~isnan(ya) & ~isnan(yb));
    if numel(good) < 30, continue; end

    for i = 1:p
        yab_i = Y_AB(:,i,k);
        s1b   = nan(n_boot,1);
        stb   = nan(n_boot,1);
        for b = 1:n_boot
            idx  = good(randi(numel(good), numel(good), 1));
            Vb   = var([ya(idx); yb(idx)], 0);
            if Vb < 1e-12, continue; end
            d1 = yb(idx) - yab_i(idx);
            d2 = ya(idx) - yab_i(idx);
            gd = ~isnan(d1) & ~isnan(d2);
            if sum(gd) < 5, continue; end
            s1b(b) = max(0, 1 - var(d1(gd))/(2*Vb));
            stb(b) = max(0,     var(d2(gd))/(2*Vb));
        end
        s1b_valid = s1b(~isnan(s1b));
        stb_valid = stb(~isnan(stb));
        if ~isempty(s1b_valid)
            S1_CI(i,k,1) = prctile(s1b_valid,  2.5);
            S1_CI(i,k,2) = prctile(s1b_valid, 97.5);
        end
        if ~isempty(stb_valid)
            ST_CI(i,k,1) = prctile(stb_valid,  2.5);
            ST_CI(i,k,2) = prctile(stb_valid, 97.5);
        end
    end
end
fprintf('Bootstrap complete.\n');

%% ========================= RESULTS TABLE + DIAGNOSTICS =================

sobolTable = table( ...
    string(paramNames(:)), string(paramGroups(:)), ...
    S1(:,1), ST(:,1), S1(:,2), ST(:,2), S1(:,3), ST(:,3), ...
    S1(:,4), ST(:,4), S1(:,5), ST(:,5), ...
    'VariableNames', {'Parameter','Group', ...
    'S1_Composite','ST_Composite','S1_NH4','ST_NH4', ...
    'S1_NO3','ST_NO3','S1_TKN','ST_TKN','S1_ON','ST_ON'});
sobolTable = sortrows(sobolTable, 'ST_Composite', 'descend');

fprintf('\n=== Sobol'' Indices (ranked by ST — Composite) ===\n');
disp(sobolTable(:, {'Parameter','Group','S1_Composite','ST_Composite'}));

fprintf('\n--- Reliability Diagnostics (Composite) ---\n');
fprintf('Sum S1 = %.3f  (should be <= 1.0)\n', sum(S1(~isnan(S1(:,1)),1)));
fprintf('Max ST 95%% CI half-width = %.3f  (target < 0.05)\n', ...
    safe_max((ST_CI(:,1,2)-ST_CI(:,1,1))/2));

hydroIdx = strcmp(paramGroups,'Hydrological');
nitroIdx = strcmp(paramGroups,'Nitrogen');
fprintf('\n--- Hydro vs Nitrogen (TKN — ST) ---\n');
fprintf('Max ST  Hydrological: %.4f\n', safe_max(ST(hydroIdx,4)));
fprintf('Max ST  Nitrogen:     %.4f\n', safe_max(ST(nitroIdx,4)));

%% ========================= FIGURES ======================================

[~, sort_idx] = sort(ST(:,1), 'descend');
xPos = 1:p;
bw   = 0.35;

% Figure 1: S1 and ST bar chart
fig1 = figure('Name','Sobol Composite','Color','w','Position',[80 80 1100 430]);
bar(xPos-bw/2, S1(sort_idx,1), bw, 'FaceColor',[0.35 0.60 0.85], ...
    'EdgeColor','none','DisplayName','S_1 (first-order)');
hold on;
bar(xPos+bw/2, ST(sort_idx,1), bw, 'FaceColor',[0.85 0.35 0.20], ...
    'EdgeColor','none','DisplayName','S_T (total-effect)');
for i = 1:p
    ii = sort_idx(i);
    lo = ST_CI(ii,1,1); hi = ST_CI(ii,1,2);
    if ~isnan(lo) && ~isnan(hi)
        line([xPos(i)+bw/2 xPos(i)+bw/2],[lo hi],'Color','k','LineWidth',1.2,'HandleVisibility','off');
    end
end
set(gca,'XTick',xPos,'XTickLabel',paramNames(sort_idx), ...
    'XTickLabelRotation',38,'TickLabelInterpreter','none','FontSize',8);
ylabel('Sobol'' Index','FontSize',11);
title(['Coupled Sobol'' GSA — Composite Score  |  N = ' num2str(N_base) ...
    '  (' num2str(total_evals) ' total evaluations)'],'FontSize',11);
legend('Location','northeast'); grid on; box on;
ylim([0 min(1.1, safe_max(ST(:,1))*1.35)]);

lastHydroPos = find(strcmp(paramGroups(sort_idx),'Hydrological'),1,'last');
if ~isempty(lastHydroPos) && lastHydroPos < p
    xline(lastHydroPos+0.5,'k--','LineWidth',0.9);
end

% Figure 2: Normalised ST heatmap
fig2 = figure('Name','Sobol Heatmap','Color','w','Position',[100 100 540 700]);
col_max = max(ST, [], 1);  col_max(col_max == 0) = 1;
ST_norm = bsxfun(@rdivide, ST, col_max);
ST_norm(~isfinite(ST_norm)) = 0;
imagesc(ST_norm(sort_idx,:)); colormap(parula); colorbar; clim([0 1]);
set(gca,'XTick',1:n_outputs,'XTickLabel',outputNames,'FontSize',9);
set(gca,'YTick',1:p,'YTickLabel',paramNames(sort_idx), ...
    'TickLabelInterpreter','none','FontSize',8);
xlabel('Output Variable','FontSize',10);
ylabel('Parameter (ranked by ST — Composite)','FontSize',10);
title(['Coupled Sobol'' GSA — Normalised S_T  |  N = ' num2str(N_base)],'FontSize',11);
for row = 1:p
    for col = 1:n_outputs
    val = ST_norm(sort_idx(row),col);
    if ~isnan(val)
        text(col,row,sprintf('%.2f',val),'HorizontalAlignment','center', ...
            'FontSize',7,'Color','w','FontWeight','bold');
    end
    end
end
if ~isempty(lastHydroPos) && lastHydroPos < p
    yline(lastHydroPos+0.5,'w-','LineWidth',2.5);
end

% Figure 3: S1 vs ST scatter (interaction indicator)
fig3 = figure('Name','Sobol S1 vs ST','Color','w','Position',[120 120 520 480]);
hold on;
for i = 1:p
    col = [0.2 0.4 0.7];
    if strcmp(paramGroups{i},'Nitrogen'), col = [0.8 0.2 0]; end
    scatter(S1(i,1),ST(i,1),75,col,'filled');
    text(S1(i,1)*1.03,ST(i,1),paramNames{i},'FontSize',7,'Interpreter','none');
end
% Version-safe max ignoring NaN/Inf — no toolbox required
all_vals = [S1(:,1); ST(:,1)];
all_vals = all_vals(isfinite(all_vals));
if isempty(all_vals) || max(all_vals) <= 0
    max_val = 1;
else
    max_val = max(all_vals) * 1.15;
end
line([0 max_val],[0 max_val],'k--','LineWidth',0.9);
text(max_val*0.55,max_val*0.5,'S_T = S_1 (additive)','FontSize',8, ...
    'Color',[0.45 0.45 0.45],'Rotation',42);
scatter(nan,nan,75,[0.2 0.4 0.7],'filled','DisplayName','Hydrological');
scatter(nan,nan,75,[0.8 0.2 0],'filled','DisplayName','Nitrogen');
legend('Location','best');
xlabel('S_1 (First-Order)','FontSize',11);
ylabel('S_T (Total-Effect)','FontSize',11);
title('Sobol'' — Interaction Detection (Composite Score)','FontSize',11);
xlim([0 max_val]); ylim([0 max_val]); grid on; box on;


%% ========================= FIGURE 4: RESULTS TABLE ======================
% Rendered as a colour-coded figure so it exports cleanly with
% exportgraphics.  Parameters are sorted by ST_Composite (descending).
% Cells are shaded by value: dark = high sensitivity.

nRows = height(sobolTable);

% Columns to display: label | S1 | ST for each output
colLabels  = {'Parameter','Group', ...
              'S_1 Comp','S_T Comp', ...
              'S_1 NH4', 'S_T NH4', ...
              'S_1 NO3', 'S_T NO3', ...
              'S_1 TKN', 'S_T TKN', ...
              'S_1 ON',  'S_T ON'};
nCols = numel(colLabels);

% Gather numeric data in display order
numData = [ ...
    sobolTable.S1_Composite, sobolTable.ST_Composite, ...
    sobolTable.S1_NH4,       sobolTable.ST_NH4, ...
    sobolTable.S1_NO3,       sobolTable.ST_NO3, ...
    sobolTable.S1_TKN,       sobolTable.ST_TKN, ...
    sobolTable.S1_ON,        sobolTable.ST_ON];   % nRows x 10

fig4 = figure('Name','Sobol Indices Table','Color','w', ...
    'Position',[50 50 1150 620]);
ax4 = axes(fig4,'Visible','off');
ax4.Position = [0 0 1 1];

% Layout constants
rowH    = 0.048;           % row height (fraction of figure)
topY    = 0.95;            % top of header row
colX    = [0.01, 0.10, 0.19, 0.28, 0.37, 0.46, 0.55, 0.64, 0.73, 0.82, 0.91, 1.00];
% colX defines LEFT edge of each column (12 columns)
colW    = diff(colX);      % width of each column
colXc   = colX(1:end-1) + colW/2;   % centre of each column

headerClr  = [0.20 0.20 0.20];   % dark grey header background
headerTxt  = [1 1 1];
hydroClr   = [0.85 0.92 1.00];   % light blue — hydrological rows
nitroClr   = [1.00 0.91 0.87];   % light orange — nitrogen rows
nanClr     = [0.93 0.93 0.93];   % grey for NaN cells

% S1 pair columns (3,5,7,9,11 → index 1-based: 3,5,7,9,11)
s1Cols  = [3 5 7 9 11];   % column indices (1-based) that hold S1 values
stCols  = [4 6 8 10 12];  % column indices that hold ST values

% Colour map for value cells: white → deep colour
cmap_s1 = @(v) [1-v*0.55,  1-v*0.25,  1-v*0.00];   % blue tint for S1
cmap_st = @(v) [1-v*0.00,  1-v*0.45,  1-v*0.65];   % orange tint for ST

% ---- Draw header row ----
y0 = topY;
rectangle(ax4,'Position',[colX(1), y0-rowH, colX(end)-colX(1), rowH], ...
    'FaceColor',headerClr,'EdgeColor','none');
for c = 1:nCols
    text(ax4, colXc(c), y0 - rowH/2, colLabels{c}, ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Color',headerTxt,'FontSize',7.5,'FontWeight','bold', ...
        'Interpreter','none','Units','normalized');
end

% ---- Draw data rows ----
for r = 1:nRows
    y0 = topY - r * rowH;
    isHydro = strcmp(char(sobolTable.Group(r)),'Hydrological');
    rowBg   = ternary_clr(isHydro, hydroClr, nitroClr);

    % Row background
    rectangle(ax4,'Position',[colX(1), y0, colX(end)-colX(1), rowH], ...
        'FaceColor',rowBg,'EdgeColor',[0.75 0.75 0.75],'LineWidth',0.4);

    % Column 1: Parameter name
    text(ax4, colX(1)+0.002, y0+rowH/2, char(sobolTable.Parameter(r)), ...
        'VerticalAlignment','middle','FontSize',7.5,'FontWeight','bold', ...
        'Interpreter','none','Units','normalized');

    % Column 2: Group
    text(ax4, colXc(2), y0+rowH/2, char(sobolTable.Group(r)), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontSize',6.5,'Color',[0.35 0.35 0.35],'Interpreter','none', ...
        'Units','normalized');

    % Numeric columns 3-12
    for c = 3:nCols
        val = numData(r, c-2);   % numData is columns 3..12 → offset by 2
        isS1col = ismember(c, s1Cols);

        if isnan(val)
            cellClr = nanClr;
            txt = '—';
        else
            v = min(max(val,0),1);
            if isS1col
                cellClr = cmap_s1(v);
            else
                cellClr = cmap_st(v);
            end
            txt = sprintf('%.3f', val);
        end

        % Shade cell
        rectangle(ax4,'Position',[colX(c), y0, colW(c), rowH], ...
            'FaceColor',cellClr,'EdgeColor',[0.75 0.75 0.75],'LineWidth',0.4);

        % Value text
        txtClr = [0 0 0];
        if ~isnan(val) && val > 0.5, txtClr = [0.1 0.1 0.1]; end
        text(ax4, colXc(c), y0+rowH/2, txt, ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontSize',7,'Color',txtClr,'Units','normalized');
    end
end

% ---- Legend strip at bottom ----
legY = topY - (nRows+0.8)*rowH;
rectangle(ax4,'Position',[0.01, legY, 0.12, rowH*0.7], ...
    'FaceColor',hydroClr,'EdgeColor',[0.6 0.6 0.6]);
text(ax4, 0.145, legY+rowH*0.35, 'Hydrological parameter', ...
    'VerticalAlignment','middle','FontSize',7,'Units','normalized');
rectangle(ax4,'Position',[0.35, legY, 0.12, rowH*0.7], ...
    'FaceColor',nitroClr,'EdgeColor',[0.6 0.6 0.6]);
text(ax4, 0.485, legY+rowH*0.35, 'Nitrogen parameter', ...
    'VerticalAlignment','middle','FontSize',7,'Units','normalized');

% Sample S1/ST colour chips
s1samp = cmap_s1(0.65);
stSamp = cmap_st(0.65);
rectangle(ax4,'Position',[0.62, legY, 0.05, rowH*0.7], ...
    'FaceColor',s1samp,'EdgeColor',[0.6 0.6 0.6]);
text(ax4, 0.68, legY+rowH*0.35, 'S_1 (first-order)', ...
    'VerticalAlignment','middle','FontSize',7,'Units','normalized');
rectangle(ax4,'Position',[0.80, legY, 0.05, rowH*0.7], ...
    'FaceColor',stSamp,'EdgeColor',[0.6 0.6 0.6]);
text(ax4, 0.86, legY+rowH*0.35, 'S_T (total-effect)', ...
    'VerticalAlignment','middle','FontSize',7,'Units','normalized');

title(ax4, sprintf( ...
    'Coupled Sobol'' GSA — First-Order (S_1) and Total-Effect (S_T) Indices  |  N = %d', ...
    N_base), 'FontSize',10,'FontWeight','bold','Units','normalized', ...
    'Position',[0.5, 0.985, 0]);

xlim(ax4,[0 1]); ylim(ax4,[0 1]);

%% ========================= SAVE =========================================

timestamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
save(['GSA_Sobol_results_' timestamp '.mat'], ...
    'S1','ST','S1_CI','ST_CI','Y_A','Y_B','Y_AB', ...
    'sobolTable','paramNames','paramGroups','bounds','N_base','total_evals');
writetable(sobolTable, ['GSA_Sobol_summary_' timestamp '.csv']);
exportgraphics(fig1,['GSA_Sobol_barChart_' timestamp '.png'],'Resolution',300);
exportgraphics(fig2,['GSA_Sobol_heatmap_'  timestamp '.png'],'Resolution',300);
exportgraphics(fig3,['GSA_Sobol_S1vsST_'   timestamp '.png'],'Resolution',300);
exportgraphics(fig4,['GSA_Sobol_table_'    timestamp '.png'],'Resolution',300);

fprintf('\nDone. Saved with timestamp: %s\n', timestamp);

%% ========================= LOCAL FUNCTION ===============================


function v = safe_max(x)
% Returns max of finite elements; returns NaN if none exist.
    x = x(isfinite(x));
    if isempty(x); v = NaN; else; v = max(x); end
end

function out = ternary_clr(cond, a, b)
    if cond; out = a; else; out = b; end
end

function X_phys = norm_to_physical(X_norm, bounds, scaleType)
    [n, p_] = size(X_norm);
    X_phys  = zeros(n, p_);
    for j = 1:p_
        lb = bounds(j,1); ub = bounds(j,2);
        if strcmp(scaleType{j},'log')
            X_phys(:,j) = 10.^(log10(lb)+X_norm(:,j)*(log10(ub)-log10(lb)));
        else
            X_phys(:,j) = lb + X_norm(:,j)*(ub-lb);
        end
    end
end
