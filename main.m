% MAIN Run the complete chimney finite-element analysis.
% Keep this script and all supporting .m files in the same folder.
% Open this file in MATLAB and click Run.
clear;
clc;

%% Locate project and check dependencies
projectFolder = fileparts(mfilename('fullpath'));
addpath(projectFolder);
required = {'export_chimney_figure','chimney_figure','chimney_parameters','generate_chimney_mesh', ...
    'shape_functions','conduction_matrix','convection_matrix', ...
    'assemble_chimney_system','solve_chimney_temperature','compute_chimney_flux'};
for i = 1:numel(required)
    assert(exist(fullfile(projectFolder,[required{i},'.m']),'file')==2, ...
        'Missing required file: %s.m',required{i});
end
outputFolder = fullfile(projectFolder, ...
    ['results_',datestr(now,'yyyymmdd_HHMMSS_FFF')]);
mkdir(outputFolder);

%% Solve all configured meshes
model = chimney_parameters();
nMeshes = numel(model.mesh.divisions);
results = struct([]);
summaryData = zeros(nMeshes,9);
for m = 1:nMeshes
    mesh = generate_chimney_mesh(model,model.mesh.divisions(m));
    [T,info] = solve_chimney_temperature(model,mesh);
    flux = compute_chimney_flux(model,mesh,T);
    results(m).label = model.mesh.labels{m};
    results(m).mesh = mesh;
    results(m).temperature = T;
    results(m).info = info;
    results(m).flux = flux;
    summaryData(m,:) = [mesh.nElements,mesh.nNodes,numel(mesh.freeNodes), ...
        min(T),max(T),info.heatLoss,info.heatInput, ...
        info.energyError,max(flux.magnitude)];

    % Nodal temperature table
    nodeTable = table((1:mesh.nNodes)',mesh.nodes(:,1),mesh.nodes(:,2),T, ...
        'VariableNames',{'Node','x_m','y_m','Temperature_C'});
    writetable(nodeTable,fullfile(outputFolder, ...
        [model.mesh.labels{m},'_temperatures.csv']));

    % Connectivity and center-flux table; each row is one element.
    elementTable = table((1:mesh.nElements)',mesh.materialID, ...
        mesh.elements(:,1),mesh.elements(:,2),mesh.elements(:,3),mesh.elements(:,4), ...
        flux.centers(:,1),flux.centers(:,2),flux.qx,flux.qy,flux.magnitude, ...
        'VariableNames',{'Element','MaterialID','Node1','Node2','Node3','Node4', ...
        'xCenter_m','yCenter_m','qx_W_m2','qy_W_m2','qMagnitude_W_m2'});
    writetable(elementTable,fullfile(outputFolder, ...
        [model.mesh.labels{m},'_elements_flux.csv']));
    fprintf('Solved %s mesh: %d elements, Q = %.6f W/m\n', ...
        model.mesh.labels{m},mesh.nElements,info.heatLoss);
end

%% Compare mesh results
summaryTable = array2table(summaryData,'VariableNames', ...
    {'Elements','Nodes','FreeNodes','MinTemperature_C','MaxTemperature_C', ...
     'HeatLoss_W_m','HeatInput_W_m','RelativeEnergyError','MaxCenterFlux_W_m2'});
summaryTable = [table(model.mesh.labels(:),'VariableNames',{'Mesh'}),summaryTable];
relativeChangePercent = nan(nMeshes,1);
for m = 2:nMeshes
    relativeChangePercent(m) = 100*abs(summaryData(m,6)-summaryData(m-1,6)) ...
        /max(abs(summaryData(m,6)),eps);
end
summaryTable.HeatLossChange_percent = relativeChangePercent;
disp(summaryTable);
writetable(summaryTable,fullfile(outputFolder,'mesh_comparison.csv'));
save(fullfile(outputFolder,'chimney_results.mat'),'model','results','summaryTable');

%% Plot meshes
figMesh = chimney_figure('Name','Chimney meshes','Color','w');
for m = 1:nMeshes
    mesh = results(m).mesh;
    subplot(1,nMeshes,m);
    patch('Faces',mesh.elements,'Vertices',mesh.nodes, ...
        'FaceVertexCData',mesh.materialID,'FaceColor','flat','EdgeColor','k');
    axis equal tight; xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('%s: %d elements',results(m).label,mesh.nElements));
    caxis([1,2]);
end
colormap(figMesh,[.75,.75,.75;.80,.55,.35]);

%% Plot temperature fields on a common scale
figTemperature = chimney_figure('Name','Chimney temperatures','Color','w');
for m = 1:nMeshes
    mesh = results(m).mesh;
    subplot(1,nMeshes,m);
    patch('Faces',mesh.elements,'Vertices',mesh.nodes, ...
        'FaceVertexCData',results(m).temperature, ...
        'FaceColor','interp','EdgeColor','none');
    axis equal tight; xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('%s: temperature (C)',results(m).label));
    colorbar;
    caxis(sort([model.bc.ambientTemperature,model.bc.innerTemperature]));
end
colormap(figTemperature,parula);

%% Plot center-flux magnitudes and vectors on common scales
maxFlux = max(summaryData(:,9));
arrowScale = .04/max(maxFlux,eps);
figFlux = chimney_figure('Name','Chimney heat flux','Color','w');
tiles = tiledlayout(figFlux,2,nMeshes,'TileSpacing','loose','Padding','loose');
for m = 1:nMeshes
    mesh = results(m).mesh;
    flux = results(m).flux;
    ax = nexttile(tiles,m);
    patch('Faces',mesh.elements,'Vertices',mesh.nodes, ...
        'FaceVertexCData',flux.magnitude,'FaceColor','flat','EdgeColor','none');
    axis equal tight; xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('%s mesh',results(m).label));
    caxis([0,max(maxFlux,eps)]);
    if m == nMeshes
        scale = colorbar(ax);
        scale.Layout.Tile = 'south';
        scale.Label.String = 'Center heat flux magnitude (W/m^2)';
        scale.Label.FontSize = 12;
    end
    nexttile(tiles,nMeshes+m);
    patch('Faces',mesh.elements,'Vertices',mesh.nodes, ...
        'FaceColor',[.94,.94,.94],'EdgeColor','none');
    hold on;
    stride = max(1,round(mesh.divisions/12));
    cellIndex = round(flux.centers/mesh.spacing-.5);
    selected = all(mod(cellIndex,stride)==0,2);
    quiver(flux.centers(selected,1),flux.centers(selected,2), ...
        arrowScale*flux.qx(selected),arrowScale*flux.qy(selected), ...
        0,'k','LineWidth',1);
    hold off;
    axis equal tight; xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('%s vectors',results(m).label));
end
colormap(figFlux,parula);

%% Save editable figures and PNG images
figures = {figMesh,figTemperature,figFlux};
figureNames = {'meshes','temperatures','heat_flux'};
figureHeights = [3.2, 3.2, 5.8]; % inches at the 6-inch Word insertion width
for i = 1:numel(figures)
    export_chimney_figure(figures{i}, fullfile(outputFolder,figureNames{i}), figureHeights(i));
end
fprintf('\nResults saved to:\n%s\n',outputFolder);
fprintf('HeatLossChange_percent compares each mesh with the preceding mesh.\n');
fprintf('Two meshes show refinement sensitivity, not proof of convergence.\n');
fprintf('Peak center flux near sharp corners can increase with refinement.\n');

