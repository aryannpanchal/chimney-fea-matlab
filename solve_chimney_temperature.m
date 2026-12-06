function [T, info] = solve_chimney_temperature(model, mesh)
%SOLVE_CHIMNEY_TEMPERATURE Apply temperature BC and solve.
%
% CLICK RUN:
%   Solves both meshes, plots temperatures, and checks energy balance.
%
% SOLVER USAGE:
%   [T, info] = solve_chimney_temperature(model, mesh)
%
% Outputs:
%   T    : nodal temperatures in degrees Celsius
%   info : heat rates, reactions, and verification results
%
% Heat rates are per unit chimney height, in W/m.
% Keep all previously supplied MATLAB files in the same folder.


    %% Run demonstration when no inputs are supplied

    if nargin == 0

        clc;

        model = chimney_parameters();

        chimney_figure('Name', 'Chimney temperature', ...
               'Color', 'w');

        for m = 1:numel(model.mesh.divisions)

            mesh = generate_chimney_mesh( ...
                model, model.mesh.divisions(m));

            [T, info] = solve_chimney_temperature(model, mesh);

            fprintf('\n%s mesh\n', model.mesh.labels{m});

            fprintf('Free temperatures: %d\n', ...
                numel(mesh.freeNodes));

            fprintf('Temperature range: %.4f to %.4f C\n', ...
                min(T), max(T));

            fprintf('Heat supplied at inner wall: %.6f W/m\n', ...
                info.heatInput);

            fprintf('Outer convection heat loss: %.6f W/m\n', ...
                info.heatLoss);

            fprintf('Relative energy imbalance: %.3e\n', ...
                info.energyError);

            fprintf('Relative free-equation residual: %.3e\n', ...
                info.residualError);


            %% Plot nodal temperatures

            subplot(1, numel(model.mesh.divisions), m);

            patch('Faces', mesh.elements, ...
                  'Vertices', mesh.nodes, ...
                  'FaceVertexCData', T, ...
                  'FaceColor', 'interp', ...
                  'EdgeColor', 'none');

            axis equal tight;
            xlabel('x (m)');
            ylabel('y (m)');

            title(sprintf('%s: temperature (C)', ...
                model.mesh.labels{m}));

            colorbar;

            % Same color scale for both meshes.
            caxis(sort([ ...
                model.bc.ambientTemperature, ...
                model.bc.innerTemperature]));

        end

        colormap(parula);

        fprintf('\nTemperature solution complete for both meshes.\n');

        return
    end


    %% Check inputs

    if nargin ~= 2
        error('Supply model and mesh, or click Run without inputs.');
    end


    %% Assemble the original global equations

    [K, F] = assemble_chimney_system(model, mesh);


    %% Separate prescribed and unknown temperatures

    fixed = mesh.innerNodes;
    free  = mesh.freeNodes;

    T = zeros(mesh.nNodes, 1);

    % Prescribed inner-wall temperatures.
    T(fixed) = model.bc.innerTemperature;


    %% Apply direct elimination and solve

    reducedLoad = F(free) - K(free, fixed)*T(fixed);

    T(free) = K(free, free) \ reducedLoad;

    assert(all(isfinite(T)), ...
        'Temperature solution contains invalid values.');


    %% Calculate boundary reactions

    % Use ORIGINAL K and F.
    % At free nodes, this residual should be approximately zero.
    % At prescribed nodes, it gives the supplied boundary heat.
    reaction = K*T - F;

    info.heatInput = sum(reaction(fixed));

    info.residualError = ...
        norm(reaction(free)) / max(1, norm(reducedLoad));


    %% Calculate total exterior convection heat loss

    info.heatLoss = 0;

    for r = 1:size(mesh.outerEdges, 1)

        pair = mesh.outerEdges(r, 3:4);

        lengthEdge = norm( ...
            mesh.nodes(pair(2), :) - mesh.nodes(pair(1), :));

        % Exact edge integral for linearly interpolated temperature.
        averageTemperature = mean(T(pair));

        edgeHeatLoss = ...
            model.bc.convectionCoefficient * lengthEdge ...
            * (averageTemperature-model.bc.ambientTemperature);

        info.heatLoss = info.heatLoss + edgeHeatLoss;

    end


    %% Check global energy conservation

    info.energyError = ...
        abs(info.heatInput-info.heatLoss) ...
        / max([1, abs(info.heatInput), abs(info.heatLoss)]);

    info.reaction           = reaction;
    info.minimumTemperature = min(T);
    info.maximumTemperature = max(T);

    assert(info.residualError < 1e-9, ...
        'Free-node equilibrium check failed.');

    assert(info.energyError < 1e-9, ...
        'Global energy balance check failed.');


    %% Check the temperature range

    bounds = sort([ ...
        model.bc.ambientTemperature, ...
        model.bc.innerTemperature]);

    assert(min(T) >= bounds(1)-1e-8 && ...
           max(T) <= bounds(2)+1e-8, ...
        'Temperature lies outside the physical boundary-temperature range.');

end