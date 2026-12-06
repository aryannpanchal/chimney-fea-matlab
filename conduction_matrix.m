function Ke = conduction_matrix(Xe, conductivity)
%CONDUCTION_MATRIX Element conduction matrix using Gauss quadrature.
%
% CLICK RUN:
%   With no inputs, runs a demonstration and checks the results.
%
% USE FROM THE SOLVER:
%   Ke = conduction_matrix(Xe, conductivity)
%
% Inputs:
%   Xe           : 4-by-2 matrix of element node coordinates
%   conductivity : material conductivity in W/(m K)
%
% Local node order:
%   1 = upper left
%   2 = lower left
%   3 = lower right
%   4 = upper right
%
% Output:
%   Ke : 4-by-4 conduction matrix per unit chimney height
%
% Requires:
%   shape_functions.m


    %% Demonstration: runs automatically when clicking Run

    if nargin == 0

        clc;

        fprintf('Q4 conduction matrix demonstration\n\n');

        % Square element with side length 0.05 m.
        Xe = [
            0.00, 0.05
            0.00, 0.00
            0.05, 0.00
            0.05, 0.05
        ];

        names  = {'Concrete', 'Brick'};
        values = [2.0, 0.9];

        for material = 1:2

            conductivity = values(material);

            % Call this function with inputs to calculate the matrix.
            Ke = conduction_matrix(Xe, conductivity);

            % Analytical result for a square Q4 element.
            exact = conductivity/6 * [
                 4, -1, -2, -1
                -1,  4, -1, -2
                -2, -1,  4, -1
                -1, -2, -1,  4
            ];

            tolerance = 1e-12 * max(1, norm(exact, 'fro'));

            % Check numerical integration against analytical result.
            assert(norm(Ke-exact, 'fro') < tolerance, ...
                'Quadrature does not match the analytical matrix.');

            % Check symmetry.
            assert(norm(Ke-Ke', 'fro') < tolerance, ...
                'Element matrix is not symmetric.');

            % A uniform temperature produces zero conduction.
            assert(norm(Ke*ones(4,1)) < tolerance, ...
                'Constant temperature must produce zero conduction.');

            fprintf('%s: conductivity = %.2f W/(m K)\n', ...
                names{material}, conductivity);

            disp(Ke);

            fprintf(['Analytical, symmetry, and ', ...
                     'constant-field checks passed.\n\n']);
        end

        fprintf(['Demonstration complete. ', ...
                 'The chimney is not solved yet.\n']);

        return
    end


    %% Check inputs

    if nargin ~= 2
        error(['Provide both Xe and conductivity, ', ...
               'or click Run with no inputs.']);
    end

    validateattributes(Xe, {'numeric'}, ...
        {'real', 'finite', 'size', [4, 2]}, ...
        mfilename, 'Xe');

    validateattributes(conductivity, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'}, ...
        mfilename, 'conductivity');


    %% Two-point Gauss quadrature in each natural direction

    gaussPoints = [-1, 1]/sqrt(3);

    Ke = zeros(4, 4);

    for i = 1:2
        for j = 1:2

            xi  = gaussPoints(i);
            eta = gaussPoints(j);

            % Natural-coordinate derivatives.
            [~, D] = shape_functions(xi, eta);

            % Jacobian:
            % J = [dx/dxi,  dy/dxi
            %      dx/deta, dy/deta]
            J = D * Xe;

            detJ = det(J);

            if detJ <= 0 || rcond(J) < 1e-12
                error(['Invalid element: check node order ', ...
                       'and geometry.']);
            end

            % Physical-coordinate derivatives:
            % B = [dN/dx
            %      dN/dy]
            B = J \ D;

            % All four quadrature weights equal one.
            Ke = Ke + conductivity * (B' * B) * detJ;

        end
    end

end