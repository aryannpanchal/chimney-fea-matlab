function export_chimney_figure(fig, basePath, height)
% Export at final Word size, preserving physical point sizes.
    width = 6; % inches
    set(fig, 'Units', 'inches');
    fig.Position(3:4) = [width height];
    set(fig, 'PaperUnits', 'inches', 'PaperSize', [width height], ...
        'PaperPosition', [0 0 width height], 'PaperPositionMode', 'manual');
    drawnow;
    savefig(fig, [basePath '.fig']);
    print(fig, [basePath '.png'], '-dpng', '-r300');
end
