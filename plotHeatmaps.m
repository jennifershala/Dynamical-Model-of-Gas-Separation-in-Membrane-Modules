function plotHeatmaps(t, z, fields, labels, t_step, ttl)
    n = numel(fields);
    figure('Color', 'w', 'Position', [100 100 300*min(n,3)+150 280*ceil(n/3)+60]);
    if n == 4
        tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    else
        tl = tiledlayout(1, n, 'TileSpacing', 'compact', 'Padding', 'compact');
    end
    title(tl, ttl, 'FontName', 'Times');

    for k = 1:n
        ax = nexttile;
        pcolor(t, z, fields{k});          % fields{k} is N x Nt
        shading interp
        colormap(ax, viridisMap(256))
        hold on
        xline(t_step, 'w--', 'LineWidth', 1.5);
        hold off
        cb = colorbar;
        cb.Label.String = labels{k};
        cb.Label.Interpreter = 'latex';
        cb.Label.FontSize = 13;
        cb.Ruler.Exponent = 0;            % no "x10^-3" offset label
        cb.Ruler.TickLabelFormat = '%.4g';
        xlabel('Time (s)')
        ylabel('$z$ (m)', 'Interpreter', 'latex')
        set(ax, 'FontName', 'Times', 'FontSize', 12, 'Layer', 'top', ...
            'TickDir', 'out', 'Box', 'on')
    end
end