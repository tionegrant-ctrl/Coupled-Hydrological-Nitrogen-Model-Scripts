function rhoTable = sensitivity_tornado_grid(resCal, paramNames, metricNames, modelLabel)
% One figure: a tornado (Spearman rho) panel per metric, shared layout.
%   resCal      : full Monte-Carlo results table (pass the whole sample, not top-N)
%   paramNames  : cellstr of parameter columns
%   metricNames : cellstr of metric columns, e.g. {'RMSE_NH4','RMSE_NO3','RMSE_TKN','RMSE_ON'}
%   modelLabel  : title string

    paramNames  = cellstr(paramNames);
    metricNames = cellstr(metricNames);
    nP = numel(paramNames);  nM = numel(metricNames);

    % Spearman rho for every (param, metric)
    rho = nan(nP, nM);
    for m = 1:nM
        ym = resCal.(metricNames{m});
        for i = 1:nP
            xi = resCal.(paramNames{i});
            ok = ~(isnan(xi) | isnan(ym));
            if nnz(ok) >= 3
                rho(i,m) = corr(xi(ok), ym(ok), 'Type','Spearman');
            end
        end
    end

    % Shared row order (least -> most sensitive, so most lands on top)
    ma = mean(abs(rho), 2, 'omitnan');  ma(isnan(ma)) = 0;
    [~, ord] = sort(ma, 'ascend');
    pS = paramNames(ord);  rhoS = rho(ord, :);

    nCols = ceil(sqrt(nM));  nRows = ceil(nM / nCols);
    figure('Name', sprintf('%s | Sensitivity tornado grid', modelLabel), ...
        'Color','w','Units','normalized','Position',[0.08 0.08 0.80 0.82]);
    tl = tiledlayout(nRows, nCols, 'TileSpacing','compact', 'Padding','compact');

    cBlue = [0.10 0.40 0.75];   cRed = [0.75 0.15 0.10];
    for m = 1:nM
        ax = nexttile; hold(ax,'on');
        for i = 1:nP
            v = rhoS(i,m);  if isnan(v), v = 0; end
            if v <= 0, fc = cBlue; else, fc = cRed; end
            barh(ax, i, v, 0.6, 'FaceColor', fc, 'EdgeColor','none');
        end
        xline(ax, 0, 'k-', 'LineWidth', 1); hold(ax,'off');
        yticks(ax, 1:nP);  ylim(ax, [0.5 nP+0.5]);  xlim(ax, [-1 1]);
        if mod(m-1, nCols) == 0, yticklabels(ax, pS); else, set(ax,'YTickLabel',{}); end
        grid(ax,'on'); box(ax,'off'); set(ax,'FontSize',8);
        xlabel(ax, 'Spearman \rho','FontSize',9);
        title(ax, metricNames{m}, 'Interpreter','none','FontSize',10,'FontWeight','bold');
    end

    % Shared legend along the bottom
    hold(ax,'on');
    hB = patch(ax, NaN, NaN, cBlue, 'EdgeColor','none');
    hR = patch(ax, NaN, NaN, cRed,  'EdgeColor','none');
    hold(ax,'off');
    lg = legend([hB hR], {'\uparrow param \rightarrow \downarrow error', ...
                          '\uparrow param \rightarrow \uparrow error'}, ...
                'Orientation','horizontal','FontSize',9);
    lg.Layout.Tile = 'south';
    title(tl, sprintf('%s — Parameter Sensitivity by Species (Spearman \\rho)', modelLabel), ...
        'FontSize',13,'FontWeight','bold','Interpreter','tex');

    rhoTable = array2table(rho, 'RowNames', paramNames, ...
        'VariableNames', matlab.lang.makeValidName(metricNames));
end