function model = chimney_parameters()
%CHIMNEY_PARAMETERS Geometry, materials, boundary conditions, and meshes.
%
% Coordinates:
%   Origin at the lower-left corner of the outer square.
%
% Units:
%   Length                 m
%   Temperature            degrees Celsius
%   Thermal conductivity   W/(m K)
%   Convection coefficient W/(m^2 K)
%
% The formulation is per unit chimney height.

    %% Geometry

    model.geometry.outerSide     = 0.60;
    model.geometry.interfaceSide = 0.40;
    model.geometry.openingSide   = 0.20;

    L = model.geometry.outerSide;
    C = model.geometry.interfaceSide;
    F = model.geometry.openingSide;

    % These intervals apply to BOTH x and y.
    model.geometry.outerBounds = [0, L];

    model.geometry.interfaceBounds = ...
        [(L-C)/2, (L+C)/2];

    model.geometry.openingBounds = ...
        [(L-F)/2, (L+F)/2];


    %% Material properties

    % Material ID 1: concrete
    % Material ID 2: brick
    model.material.concreteID = 1;
    model.material.brickID    = 2;

    model.material.name = {'Concrete', 'Brick'};

    % Indexed by material ID.
    model.material.conductivity = [2.0; 0.9];


    %% Boundary conditions

    model.bc.innerTemperature      = 140.0;
    model.bc.ambientTemperature    = 10.0;
    model.bc.convectionCoefficient = 60.0;


    %% Mesh specifications

    % Cells per side of the OUTER square.
    model.mesh.labels    = {'coarse', 'fine'};
    model.mesh.divisions = [10, 25];
    model.mesh.concreteLayers = [3, 8];
    model.mesh.brickLayers = [2, 7];
    model.mesh.spacing   = L ./ model.mesh.divisions;


    %% Q4 local node convention

    % Counterclockwise, starting at upper left:
    % 1 = upper left
    % 2 = lower left
    % 3 = lower right
    % 4 = upper right

    % Columns: [xi, eta]
    model.element.naturalCoordinates = [
        -1,  1
        -1, -1
         1, -1
         1,  1
    ];

    % Rows: left, bottom, right, top
    model.element.edgeNodes = [
        1, 2
        2, 3
        3, 4
        4, 1
    ];

    model.element.edgeNames = ...
        {'left', 'bottom', 'right', 'top'};


    %% Coordinate comparison tolerance

    model.coordinateTolerance = 1.0e-10 * L;


    %% Check inputs

    assert(0 < F && F < C && C < L, ...
        'Require 0 < opening < interface < outer.');

    assert(all(model.material.conductivity > 0), ...
        'Thermal conductivities must be positive.');

end
