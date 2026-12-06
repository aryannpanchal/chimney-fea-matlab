function [N, D] = shape_functions(xi, eta)
%SHAPE_FUNCTIONS Q4 shape functions and natural derivatives.
%
% Usage:
%   [N, D] = shape_functions(xi, eta)
%
% Inputs:
%   xi, eta : natural coordinates, normally in [-1, 1]
%
% Local node order:
%   1 = upper left   (-1, +1)
%   2 = lower left   (-1, -1)
%   3 = lower right  (+1, -1)
%   4 = upper right  (+1, +1)
%
% Outputs:
%   N : 1-by-4 row vector
%       [N1, N2, N3, N4]
%
%   D : 2-by-4 matrix
%       Row 1: derivatives with respect to xi
%       Row 2: derivatives with respect to eta

    %% Check inputs

    validateattributes(xi, {'numeric'}, ...
        {'scalar', 'real', 'finite'}, mfilename, 'xi');

    validateattributes(eta, {'numeric'}, ...
        {'scalar', 'real', 'finite'}, mfilename, 'eta');


    %% Shape functions

    N = 0.25 * [ ...
        (1-xi)*(1+eta), ...
        (1-xi)*(1-eta), ...
        (1+xi)*(1-eta), ...
        (1+xi)*(1+eta)];


    %% Natural-coordinate derivatives

    D = 0.25 * [ ...
        -(1+eta), -(1-eta),  (1-eta),  (1+eta); ...
         (1-xi),  -(1-xi),  -(1+xi),   (1+xi)];

end