function sensitivity_box_grid(resCal, paramNames, metricNames, modelLabel, topFrac)
% One figure: normalised top-run parameter boxplots, a panel per metric.
    if nargin < 5, topFrac = 0.10; end
    paramNames  = cellstr(paramNames);  metricNames = cellstr(metricNames);
    nP = numel(paramNames);  nM = numel(metricNames);
    nCols = ceil(sqrt(nM));  nRows = ceil(nM / nCols);

    figure('Name', sprintf('%s | Top-run parameter distributions', modelLabel), ...
        'Color','w','Units','normalized','Position',[0.06 0.08 0.86 0.82]);
    tl = tiledlayout(nRows, nCols, 'TileSpacing','compact', 'Padding','compact');

    for m = 1:nM
        T = resCal(~isnan(resCal.(metricNames{m})), :);
        T = sortrows(T, metricNames{m}, 'ascend');          % lower RMSE = better
        topN = min(height(T), max(10, round(topFrac*height(T))));
        Ttop = T(1:topN, :);

        vals = [];  grp = [];
        for i = 1:nP
            lo = min(T.(paramNames{i}));  hi = max(T.(paramNames{i}));
            if hi > lo, vn = (Ttop.(paramNames{i}) - lo)/(hi - lo);
            else,       vn = 0.5*ones(height(Ttop),1); end
            vals = [vals; vn(:)];  grp = [grp; repmat(i, numel(vn), 1)];
        end

        nexttile;
        boxplot(vals, grp, 'Labels', paramNames, 'LabelOrientation','inline', ...
            'Colors',[0.10 0.40 0.75], 'Symbol','r+', 'Widths',0.55, 'Whisker',1.5);
        set(findobj(gca,'Tag','Median'),'LineWidth',1.6,'Color',[0.80 0.15 0.10]);
        yline(0.5,'k--','LineWidth',0.6,'Alpha',0.5);  ylim([0 1]);
        grid on; set(gca,'FontSize',8);
        title(metricNames{m}, 'Interpreter','none','FontSize',10,'FontWeight','bold');
        if mod(m-1,nCols)==0, ylabel('Normalised (0=min, 1=max)','FontSize',8); end
    end
    title(tl, sprintf('%s — Top %.0f%% Runs: Parameter Distributions by Species', ...
        modelLabel, topFrac*100), 'FontSize',13,'FontWeight','bold','Interpreter','none');
end