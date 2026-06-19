function sensTable = sensitivity_plots(resCal, paramNames, metricName, modelLabel, varargin)
% SENSITIVITY_PLOTS  Global sensitivity analysis
%
%   Figure 1 — Tornado / bar chart of Spearman ρ for all parameters
%   Figure 2 — Scatter grid (all params vs metric, sorted by |ρ|, ρ in title)
%   Figure 3 — Single normalised boxplot for top-N runs (all params on one axis)

%   Usage:
%     sensTable = sensitivity_plots(resCal, paramNames, metricName, modelLabel, ...
%                     'TopFrac', 0.10, 'MinTopN', 10, 'ExportCSV', true);

    %% ---- Parse options ----
    ip = inputParser;
    addParameter(ip, 'TopFrac',   0.10);
    addParameter(ip, 'MinTopN',   10);
    addParameter(ip, 'ExportCSV', true);
    parse(ip, varargin{:});

    topFrac   = ip.Results.TopFrac;
    minTopN   = ip.Results.MinTopN;
    exportCSV = ip.Results.ExportCSV;

    paramNames = cellstr(paramNames);
    nP         = numel(paramNames);

    %% ---- Filter valid rows ----
    keepVars = [paramNames, {metricName}];
    valid    = true(height(resCal), 1);
    for i = 1:numel(keepVars)
        valid = valid & ~isnan(resCal.(keepVars{i}));
    end
    T = resCal(valid, :);

    if height(T) < 3
        warning('Too few valid rows for sensitivity analysis of %s.', metricName);
        sensTable = table();
        return
    end

    %% ---- Spearman correlations ----
    rho = nan(nP, 1);
    for i = 1:nP
        rho(i) = corr(T.(paramNames{i}), T.(metricName), ...
                      'Type','Spearman','Rows','complete');
    end

    %% ---- Build & print sensitivity table ----
    sensTable = table(string(paramNames(:)), rho, abs(rho), ...
        'VariableNames', {'Parameter','Spearman_rho','Abs_Spearman_rho'});
    sensTable = sortrows(sensTable, 'Abs_Spearman_rho', 'descend');

    fprintf('\n%s Parameter Sensitivity ranking (%s)- Spearman Rank Correlation:\n', ...
        modelLabel, metricName);
    disp(sensTable)

    % Sort for plotting (most sensitive first)
    [~, sidx]      = sort(abs(rho), 'descend');
    sortedParams   = paramNames(sidx);
    sortedRho      = rho(sidx);

    %% ================================================================
    %% FIGURE 1 — Tornado bar chart
    %% ================================================================
    figure('Name', sprintf('%s | %s – Correlation Ranking', modelLabel, metricName), ...
        'Color','w','Units','normalized','Position',[0.05 0.15 0.38 0.65]);

    yPos = nP:-1:1;          % top = most sensitive
    hold on;
    for i = 1:nP
        if sortedRho(i) <= 0
            fc = [0.10 0.40 0.75];   % blue  – higher param → lower error
        else
            fc = [0.75 0.15 0.10];   % red   – higher param → higher error
        end
        barh(yPos(i), sortedRho(i), 0.60, 'FaceColor', fc, 'EdgeColor','none');
    end
    xline(0, 'k-', 'LineWidth', 1.2);
    hold off;

    % yticks must be ascending; yPos is nP:-1:1 so flip labels to match
    yticks(1:nP);
    yticklabels(flip(sortedParams));
    set(gca, 'YDir','normal', 'FontSize', 10);
    xlim([-1 1]);
    xlabel('Spearman \rho', 'FontSize', 11);
    title(sprintf('%s – Sensitivity to %s', modelLabel, metricName), ...
        'FontSize', 12, 'FontWeight','bold', 'Interpreter','none');
    grid on; box off;

    % Legend
    hold on;
    pp(1) = patch(NaN, NaN, [0.10 0.40 0.75], 'EdgeColor','none');
    pp(2) = patch(NaN, NaN, [0.75 0.15 0.10], 'EdgeColor','none');
    legend(pp, {'\uparrow param  \rightarrow  \downarrow error', ...
                '\uparrow param  \rightarrow  \uparrow error'}, ...
        'Location','southeast', 'FontSize', 9);
    hold off;

    %% ================================================================
    %% FIGURE 2 — Scatter grid (all parameters, sorted by |ρ|)
    %% ================================================================
    nCols = 4;
    nRows = ceil(nP / nCols);

    figure('Name', sprintf('%s | %s – Scatter Grid', modelLabel, metricName), ...
        'Color','w','Units','normalized','Position',[0.05 0.05 0.90 0.88]);
    tl = tiledlayout(nRows, nCols, 'Padding','compact', 'TileSpacing','compact');
    title(tl, sprintf('%s  –  Parameter Scatter vs %s  (sorted by |\\rho|)', ...
        modelLabel, metricName), ...
        'FontSize', 13, 'FontWeight','bold', 'Interpreter','tex');

    for i = 1:nP
        pName  = sortedParams{i};
        rhoVal = sortedRho(i);

        % Colour by |rho| strength
        absRho = abs(rhoVal);
        if     absRho > 0.50,  dotColor = [0.10 0.40 0.75];   % strong  – blue
        elseif absRho > 0.20,  dotColor = [0.40 0.65 0.90];   % moderate – light blue
        else,                  dotColor = [0.70 0.70 0.70];   % weak    – grey
        end

        nexttile;
        scatter(T.(pName), T.(metricName), 10, dotColor, 'filled', ...
            'MarkerFaceAlpha', 0.45);
        hold on;

        % Lowess trend line
        xv   = T.(pName);
        yv   = T.(metricName);
        good = ~(isnan(xv) | isnan(yv));
        if sum(good) > 10
            try
                [xsrt, si] = sort(xv(good));
                ysm = smooth(xv(good), yv(good), 0.4, 'loess');
                plot(xsrt, ysm(si), 'r-', 'LineWidth', 1.6);
            catch
            end
        end
        hold off;

        xlabel(pName,    'Interpreter','none', 'FontSize', 8);
        ylabel(metricName,'Interpreter','none', 'FontSize', 8);
        title(sprintf('\\rho = %.3f', rhoVal), 'FontSize', 9, 'FontWeight','bold');
        grid on;
        set(gca,'FontSize', 8);
    end

    % Hide unused tiles
    for i = nP+1 : nRows*nCols
        nexttile; axis off;
    end

    %% ================================================================
    %% FIGURE 3 — Single normalised boxplot (all params, one screen)
    %% ================================================================
    topN  = max(minTopN, round(topFrac * height(T)));
    topN  = min(topN, height(T));
    Ttop  = T(1:topN, :);

    % Normalise every parameter to [0,1] relative to its calibration bounds
    % (full-sample min/max used as proxy for bounds)
    allVals   = [];
    allGroups = [];
    for i = 1:nP
        pName  = sortedParams{i};
        vals   = Ttop.(pName);
        bLow   = min(T.(pName));
        bHigh  = max(T.(pName));
        if bHigh > bLow
            vn = (vals - bLow) / (bHigh - bLow);
        else
            vn = 0.5 * ones(size(vals));
        end
        allVals   = [allVals;   vn(:)];
        allGroups = [allGroups; repmat(i, numel(vn), 1)];
    end

    figure('Name', sprintf('%s | %s – Parameter Distributions (Top %.0f%%)', ...
        modelLabel, metricName, topFrac*100), ...
        'Color','w','Units','normalized','Position',[0.05 0.10 0.88 0.48]);

    boxplot(allVals, allGroups, ...
        'Labels',           sortedParams, ...
        'LabelOrientation', 'inline', ...
        'Colors',           [0.10 0.40 0.75], ...
        'Symbol',           'r+', ...
        'Widths',           0.55, ...
        'Whisker',          1.5);

    % Thicken medians and colour them red for visibility
    set(findobj(gca,'Tag','Median'), 'LineWidth', 2.0, 'Color', [0.80 0.15 0.10]);

    % Reference line at 0.5 (mid-range)
    yline(0.5, 'k--', 'LineWidth', 0.8, 'Alpha', 0.5);

    ylabel('Normalised value  (0 = bound min,  1 = bound max)', 'FontSize', 10);
    title(sprintf('%s  –  Top %.0f%% Runs: Parameter Distributions vs %s', ...
        modelLabel, topFrac*100, metricName), ...
        'FontSize', 12, 'FontWeight','bold', 'Interpreter','none');
    grid on;
    set(gca,'FontSize', 10);

    %% ---- Export CSV ----
    if exportCSV
        fname = sprintf('%s_parameter_sensitivity_%s.csv', modelLabel, metricName);
        fname = regexprep(fname, '[^\w\-.]', '_');
        writetable(sensTable, fname);
    end
end
