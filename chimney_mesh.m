clear;
clc;
close all;

model = chimney_parameters();

coarse = generate_chimney_mesh(model, model.mesh.divisions(1));
fine   = generate_chimney_mesh(model, model.mesh.divisions(2));

fprintf('Coarse: %d elements, %d nodes\n', ...
    coarse.nElements, coarse.nNodes);

fprintf('Fine:   %d elements, %d nodes\n', ...
    fine.nElements, fine.nNodes);

meshes = {coarse, fine};
plotTitles = {'Coarse mesh', 'Fine mesh'};

chimney_figure('Color', 'w');

for i = 1:2

    mesh = meshes{i};

    subplot(1, 2, i);

    patch('Faces', mesh.elements, ...
          'Vertices', mesh.nodes, ...
          'FaceVertexCData', mesh.materialID, ...
          'FaceColor', 'flat', ...
          'EdgeColor', 'k');

    axis equal tight;
    xlabel('x (m)');
    ylabel('y (m)');
    title(plotTitles{i});
    caxis([1, 2]);

end

% Gray = concrete; tan = brick.
colormap([
    0.75, 0.75, 0.75
    0.80, 0.55, 0.35
]);