function [K, F] = assemble_chimney_system(model, mesh)
%ASSEMBLE_CHIMNEY_SYSTEM Assemble the global thermal system.
%
% CLICK RUN:
%   Generates both meshes, assembles their systems,
%   performs checks, and plots the matrix sparsity patterns.
%
% SOLVER USAGE:
%   [K, F] = assemble_chimney_system(model, mesh)
%
% Outputs:
%   K : sparse nNodes-by-nNodes global matrix
%   F : nNodes-by-1 global convection load vector
%
% The prescribed inner temperature is applied in the next file.
%

    %% Demonstration: executes when clicking Run

    if nargin == 0

        clc;

        model = chimney_parameters();

        chimney_figure('Name', 'Global matrix structure', ...
               'Color', 'w');

        for m = 1:numel(model.mesh.divisions)

            % Generate the current mesh.
            mesh = generate_chimney_mesh( ...
                model, model.mesh.divisions(m));

            % Assemble its global matrix and load vector.
            [K, F] = assemble_chimney_system(model, mesh);


            %% Check matrix symmetry

            symmetryError = ...
                norm(K-K', 'fro') / max(1, norm(K, 'fro'));

            assert(symmetryError < 1e-10, ...
                'Global matrix is not symmetric.');


            %% Check ambient-temperature equilibrium

            % Before prescribing the hot inner temperature,
            % a uniform ambient temperature should satisfy K*T = F.
            Tambient = model.bc.ambientTemperature ...
                * ones(mesh.nNodes, 1);

            equilibriumError = ...
                norm(K*Tambient-F) / max(1, norm(F));

            assert(equilibriumError < 1e-10, ...
                'Ambient equilibrium check failed.');


            %% Check total convection load

            perimeter = 4 * model.geometry.outerSide;

            expectedLoad = ...
                model.bc.convectionCoefficient ...
                * model.bc.ambientTemperature ...
                * perimeter;

            assert(abs(sum(F)-expectedLoad) ...
                < 1e-10*max(1, abs(expectedLoad)), ...
                'Convection load does not match the perimeter.');


            %% Display results

            fprintf('%s mesh: %d elements, %d nodes\n', ...
                model.mesh.labels{m}, ...
                mesh.nElements, mesh.nNodes);

            fprintf('K: %d by %d; stored nonzeros: %d\n', ...
                size(K,1), size(K,2), nnz(K));

            fprintf('F: %d by 1; sum(F) = %.6f W/m\n', ...
                numel(F), sum(F));

            fprintf('Assembly checks passed.\n\n');

            subplot(1, numel(model.mesh.divisions), m);

            spy(K);

            title(sprintf('%s: %d nodes', ...
                model.mesh.labels{m}, mesh.nNodes));

        end

        fprintf('The 140 C inner boundary has not been applied yet.\n');
        fprintf('sum(F) is the ambient load term, not chimney heat loss.\n');

        return
    end


    %% Check number of inputs

    if nargin ~= 2
        error('Supply model and mesh, or click Run without inputs.');
    end


    %% Initialize global arrays

    K = sparse(mesh.nNodes, mesh.nNodes);
    F = zeros(mesh.nNodes, 1);


    %% Assemble conduction contributions

    for e = 1:mesh.nElements

        % Global node numbers for this element.
        nodes = mesh.elements(e, :);

        % Element coordinates in the prescribed local order.
        Xe = mesh.nodes(nodes, :);

        % Conductivity corresponding to its material.
        k = model.material.conductivity(mesh.materialID(e));

        % Element conduction matrix.
        Ke = conduction_matrix(Xe, k);

        % Add into the corresponding global rows and columns.
        K(nodes, nodes) = K(nodes, nodes) + Ke;

    end


    %% Assemble exterior convection contributions

    h    = model.bc.convectionCoefficient;
    Tinf = model.bc.ambientTemperature;

    for r = 1:size(mesh.outerEdges, 1)

        % Identify the element and its exposed local edge.
        e         = mesh.outerEdges(r, 1);
        localEdge = mesh.outerEdges(r, 2);

        nodes = mesh.elements(e, :);
        Xe    = mesh.nodes(nodes, :);

        % Four-node convection matrix and load contribution.
        [Kh, fh] = convection_matrix(Xe, localEdge, h, Tinf);

        % Add, rather than replace, previous contributions.
        K(nodes, nodes) = K(nodes, nodes) + Kh;
        F(nodes)        = F(nodes) + fh;

    end

end