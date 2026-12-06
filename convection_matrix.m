function [Kh, fh] = convection_matrix(Xe, localEdge, h, Tinf)
%CONVECTION_MATRIX Convection matrix and load for one exterior edge.
%
% CLICK RUN:
%   Runs a demonstration for a top edge of length 0.05 m.
%
% SOLVER USAGE:
%   [Kh, fh] = convection_matrix(Xe, localEdge, h, Tinf)
%
% Inputs:
%   Xe        : 4-by-2 element node coordinates
%   localEdge : 1 = left, 2 = bottom, 3 = right, 4 = top
%   h         : convection coefficient, W/(m^2 K)
%   Tinf      : ambient temperature, degrees Celsius
%
% Local node order:
%   1 = upper left
%   2 = lower left
%   3 = lower right
%   4 = upper right
%
% Outputs:
%   Kh : 4-by-4 element convection matrix
%   fh : 4-by-1 element convection load vector
%
% Both are formulated per unit chimney height.
% For multiple exposed edges, ADD their contributions.


    %% Demonstration: runs when clicking Run

    if nargin == 0

        clc;

        Xe = [
            0.00, 0.05
            0.00, 0.00
            0.05, 0.00
            0.05, 0.05
        ];

        h    = 60;
        Tinf = 10;

        % Top edge connects local nodes 4 and 1.
        [Kh, fh] = convection_matrix(Xe, 4, h, Tinf);

        % Expected values for an edge of length 0.05 m.
        expectedK = zeros(4);

        expectedK([4,1], [4,1]) = [
            1.0, 0.5
            0.5, 1.0
        ];

        expectedF = [15; 0; 0; 15];

        assert(norm(Kh-expectedK, 'fro') < 1e-12, ...
            'Convection matrix does not match expected values.');

        assert(norm(fh-expectedF) < 1e-12, ...
            'Convection load does not match expected values.');

        % If surface temperature equals ambient temperature,
        % net convective heat loss must be zero.
        assert(norm(Kh*(Tinf*ones(4,1))-fh) < 1e-12, ...
            'Ambient-equilibrium check failed.');

        fprintf('Top edge: nodes 4 and 1; length 0.05 m\n\n');

        fprintf('Convection matrix Kh:\n');
        disp(Kh);

        fprintf('Convection load vector fh:\n');
        disp(fh);

        fprintf('Analytical and ambient-equilibrium checks passed.\n');
        fprintf('This is one edge contribution, not the full solution.\n');

        return
    end


    %% Check inputs

    if nargin ~= 4
        error(['Supply Xe, localEdge, h, and Tinf; ', ...
               'or click Run without inputs.']);
    end

    validateattributes(Xe, {'numeric'}, ...
        {'real', 'finite', 'size', [4,2]}, ...
        mfilename, 'Xe');

    validateattributes(localEdge, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'integer', '>=', 1, '<=', 4}, ...
        mfilename, 'localEdge');

    validateattributes(h, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'}, ...
        mfilename, 'h');

    validateattributes(Tinf, {'numeric'}, ...
        {'real', 'finite', 'scalar'}, ...
        mfilename, 'Tinf');


    %% Identify edge nodes and calculate edge length

    edgeNodes = [
        1, 2     % Left
        2, 3     % Bottom
        3, 4     % Right
        4, 1     % Top
    ];

    pair = edgeNodes(localEdge, :);

    edgeLength = norm( ...
        Xe(pair(2), :) - Xe(pair(1), :) );

    assert(edgeLength > 0, ...
        'Convection edge must have positive length.');


    %% Calculate the two-node edge contributions

    % Exact integration for a straight edge with constant h and Tinf.
    H = h * edgeLength / 6 * [
        2, 1
        1, 2
    ];

    f = h * Tinf * edgeLength / 2 * [
        1
        1
    ];


    %% Insert into four-node element arrays

    Kh = zeros(4, 4);
    fh = zeros(4, 1);

    Kh(pair, pair) = H;
    fh(pair) = f;

end