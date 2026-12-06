function flux = compute_chimney_flux(model, mesh, T)
%COMPUTE_CHIMNEY_FLUX Calculate heat flux at element centers.
%
% CLICK RUN:
%   Solves both meshes and plots flux magnitudes and vectors.
%
% SOLVER USAGE:
%   flux = compute_chimney_flux(model, mesh, T)
%
% Outputs:
%   flux.centers   : element-center coordinates
%   flux.gradient  : [dT/dx, dT/dy] at element centers
%   flux.vector    : [qx, qy] at element centers
%   flux.qx        : x-component of heat flux
%   flux.qy        : y-component of heat flux
%   flux.magnitude : heat-flux magnitude
%
% Heat flux units: W/m^2.
% No flux averaging is performed across the material interface.


    %% Demonstration: executes when clicking Run

    if nargin == 0

        clc;

        model = chimney_parameters();

        numberMeshes = numel(model.mesh.divisions);

        meshes = cell(numberMeshes, 1);
        fields = cell(numberMeshes, 1);

        maxMagnitude = 0;


        %% Solve and calculate flux for both meshes

        for m = 1:numberMeshes

            meshes{m} = generate_chimney_mesh( ...
                model, model.mesh.divisions(m));

            [temperature, info] = ...
                solve_chimney_temperature(model, meshes{m});

            fields{m} = compute_chimney_flux( ...
                model, meshes{m}, temperature);

            maxMagnitude = max( ...
                maxMagnitude, max(fields{m}.magnitude));

            fprintf('%s mesh\n', model.mesh.labels{m});

            fprintf('Center flux magnitude: %.4f to %.4f W/m^2\n', ...
                min(fields{m}.magnitude), ...
                max(fields{m}.magnitude));

            fprintf('Total convection heat loss: %.6f W/m\n\n', ...
                info.heatLoss);

        end


        %% Plot results

        chimney_figure('Name', 'Chimney heat flux', 'Color', 'w');

        % Common arrow scale for both meshes.
        % The largest arrow is 0.04 m long in plot coordinates.
        arrowScale = 0.04 / max(maxMagnitude, eps);

        for m = 1:numberMeshes

            mesh = meshes{m};
            flux = fields{m};


            %% Heat-flux magnitude

            subplot(2, numberMeshes, m);

            patch('Faces', mesh.elements, ...
                  'Vertices', mesh.nodes, ...
                  'FaceVertexCData', flux.magnitude, ...
                  'FaceColor', 'flat', ...
                  'EdgeColor', 'none');

            axis equal tight;
            xlabel('x (m)');
            ylabel('y (m)');

            title(sprintf('%s: center |q| (W/m^2)', ...
                model.mesh.labels{m}));

            colorbar;

            % Same magnitude scale for both meshes.
            caxis([0, max(maxMagnitude, eps)]);


            %% Heat-flux vectors

            subplot(2, numberMeshes, numberMeshes+m);

            patch('Faces', mesh.elements, ...
                  'Vertices', mesh.nodes, ...
                  'FaceColor', [0.94, 0.94, 0.94], ...
                  'EdgeColor', 'none');

            hold on;

            % Reduce arrow density for finer meshes.
            stride = max(1, round(mesh.divisions/12));

            cellIndex = round( ...
                flux.centers/mesh.spacing - 0.5);

            selected = all(mod(cellIndex, stride) == 0, 2);

            % Zero disables automatic quiver scaling.
            quiver( ...
                flux.centers(selected, 1), ...
                flux.centers(selected, 2), ...
                arrowScale*flux.qx(selected), ...
                arrowScale*flux.qy(selected), ...
                0, 'k', 'LineWidth', 1);

            hold off;

            axis equal tight;
            xlabel('x (m)');
            ylabel('y (m)');

            title(sprintf('%s: flux vectors', ...
                model.mesh.labels{m}));

        end

        colormap(parula);

        fprintf(['Magnitudes are center samples, ', ...
                 'displayed uniformly per element.\n']);

        fprintf('Sharp-corner peak flux can increase with refinement.\n');

        return
    end


    %% Check inputs

    if nargin ~= 3
        error('Supply model, mesh, T; or click Run without inputs.');
    end

    validateattributes(T, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', mesh.nNodes});

    T = T(:);


    %% Initialize output arrays

    flux.centers  = zeros(mesh.nElements, 2);
    flux.gradient = zeros(mesh.nElements, 2);
    flux.vector   = zeros(mesh.nElements, 2);


    %% Shape functions and derivatives at the element center

    [N, D] = shape_functions(0, 0);


    %% Calculate element-center heat flux

    for e = 1:mesh.nElements

        nodes = mesh.elements(e, :);

        Xe = mesh.nodes(nodes, :);

        J = D * Xe;

        if det(J) <= 0 || rcond(J) < 1e-12
            error('Invalid element geometry or node order.');
        end

        % Physical derivatives of shape functions.
        B = J \ D;

        % Temperature gradient.
        gradient = B * T(nodes);

        % Element conductivity.
        k = model.material.conductivity(mesh.materialID(e));

        % Store center coordinates and gradient.
        flux.centers(e, :)  = N * Xe;
        flux.gradient(e, :) = gradient';

        % Fourier's law.
        flux.vector(e, :) = (-k * gradient)';

    end


    %% Separate components and calculate magnitude

    flux.qx = flux.vector(:, 1);
    flux.qy = flux.vector(:, 2);

    flux.magnitude = hypot(flux.qx, flux.qy);

end