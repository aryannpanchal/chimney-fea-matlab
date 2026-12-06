function mesh = generate_chimney_mesh(model, n)
%GENERATE_CHIMNEY_MESH Generate a structured Q4 chimney mesh.
%
% Usage:
%   mesh = generate_chimney_mesh(model, 10);
%   mesh = generate_chimney_mesh(model, 25);
%
% Outputs:
%   nodes          [x, y]; row number is global node ID
%   elements       [upperLeft, lowerLeft, lowerRight, upperRight]
%   materialID     material ID for each element
%   innerNodes     nodes with prescribed temperature
%   outerEdges     [elementID, localEdgeID, nodeA, nodeB]
%   outerNodes     nodes on the exterior boundary
%   freeNodes      nodes with unknown temperatures
%   elementCenters [xCenter, yCenter]
%
% Local edges:
%   1 = left, 2 = bottom, 3 = right, 4 = top

    %% Read inputs

    validateattributes(n, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'integer', 'positive'});

    % Configured meshes use concentric square rings. Other inputs retain
    % the uniform Cartesian mesh when its grid lines fit the geometry.
    idx = find(model.mesh.divisions == n, 1);
    if ~isempty(idx) && isfield(model.mesh, 'concreteLayers')
        mesh = square_ring_mesh(model, n, idx);
        return
    end

    L         = model.geometry.outerSide;
    opening   = model.geometry.openingBounds;
    interface = model.geometry.interfaceBounds;
    tol       = model.coordinateTolerance;

    h = L/n;

    % Ensure all internal boundaries coincide with grid lines.
    boundaries = [opening, interface];

    assert(all(abs(boundaries/h-round(boundaries/h)) < 1.0e-9), ...
        'Grid must align with opening and material interface.');


    %% Generate full grid

    coordinates = linspace(0, L, n+1);

    % x varies fastest in the global node numbering.
    [X, Y] = ndgrid(coordinates, coordinates);

    nodes = [X(:), Y(:)];

    ids = reshape(1:(n+1)^2, n+1, n+1);

    elements   = zeros(n*n, 4);
    materialID = zeros(n*n, 1);

    count = 0;


    %% Generate solid elements and assign materials

    for iy = 1:n
        for ix = 1:n

            % Cell-center coordinates.
            xc = (coordinates(ix) + coordinates(ix+1))/2;
            yc = (coordinates(iy) + coordinates(iy+1))/2;

            % Skip cells inside the opening.
            inOpening = ...
                xc > opening(1) && xc < opening(2) && ...
                yc > opening(1) && yc < opening(2);

            if inOpening
                continue
            end

            count = count + 1;

            % Counterclockwise: upper left, lower left,
            % lower right, upper right.
            elements(count, :) = [
                ids(ix,   iy+1), ...
                ids(ix,   iy),   ...
                ids(ix+1, iy),   ...
                ids(ix+1, iy+1)
            ];

            % With opening cells removed, cells inside the
            % interface square belong to concrete.
            inConcrete = ...
                xc > interface(1) && xc < interface(2) && ...
                yc > interface(1) && yc < interface(2);

            if inConcrete
                materialID(count) = model.material.concreteID;
            else
                materialID(count) = model.material.brickID;
            end
        end
    end

    elements   = elements(1:count, :);
    materialID = materialID(1:count);


    %% Remove unused nodes and renumber

    used = unique(elements(:));

    newID = zeros(size(nodes, 1), 1);
    newID(used) = (1:numel(used))';

    elements = reshape(newID(elements(:)), size(elements));

    nodes = nodes(used, :);


    %% Identify inner-boundary nodes

    x = nodes(:, 1);
    y = nodes(:, 2);

    lo = opening(1);
    hi = opening(2);

    onVertical = ...
        (abs(x-lo) < tol | abs(x-hi) < tol) & ...
        y >= lo-tol & y <= hi+tol;

    onHorizontal = ...
        (abs(y-lo) < tol | abs(y-hi) < tol) & ...
        x >= lo-tol & x <= hi+tol;

    innerNodes = find(onVertical | onHorizontal);


    %% Identify exterior convection edges

    outerEdges = zeros(4*n, 4);
    edgeCount  = 0;

    for e = 1:count
        for side = 1:4

            localPair = model.element.edgeNodes(side, :);
            pair = elements(e, localPair);

            % Endpoint coordinates for this edge.
            p = nodes(pair, :);

            % Both endpoints must lie on the same outer side.
            isOuter = ...
                all(abs(p(:,1))   < tol) || ...
                all(abs(p(:,1)-L) < tol) || ...
                all(abs(p(:,2))   < tol) || ...
                all(abs(p(:,2)-L) < tol);

            if isOuter
                edgeCount = edgeCount + 1;

                outerEdges(edgeCount, :) = ...
                    [e, side, pair];
            end
        end
    end

    outerEdges = outerEdges(1:edgeCount, :);


    %% Check mesh counts

    m = round(model.geometry.openingSide/h);
    c = round(model.geometry.interfaceSide/h);

    assert(count == n^2-m^2, ...
        'Incorrect number of solid elements.');

    assert(size(nodes,1) == (n+1)^2-(m-1)^2, ...
        'Incorrect number of active nodes.');

    assert(numel(innerNodes) == 4*m, ...
        'Incorrect number of inner-boundary nodes.');

    assert(edgeCount == 4*n, ...
        'Incorrect number of exterior edges.');

    assert(sum(materialID == model.material.concreteID) ...
        == c^2-m^2, ...
        'Incorrect number of concrete elements.');


    %% Check counterclockwise element orientation

    v12 = nodes(elements(:,2), :) ...
        - nodes(elements(:,1), :);

    v14 = nodes(elements(:,4), :) ...
        - nodes(elements(:,1), :);

    signedArea = ...
        v12(:,1).*v14(:,2) - v12(:,2).*v14(:,1);

    assert(all(signedArea > 0), ...
        'Element nodes must be ordered counterclockwise.');


    %% Return mesh data

    mesh.nodes      = nodes;
    mesh.elements   = elements;
    mesh.materialID = materialID;

    mesh.innerNodes = innerNodes;
    mesh.outerEdges = outerEdges;

    mesh.outerNodes = ...
        unique(reshape(outerEdges(:,3:4), [], 1));

    mesh.freeNodes = ...
        setdiff((1:size(nodes,1))', innerNodes);

    elementX = reshape(nodes(elements(:),1), size(elements));
    elementY = reshape(nodes(elements(:),2), size(elements));

    mesh.elementCenters = [
        mean(elementX, 2), ...
        mean(elementY, 2)
    ];

    mesh.nElements = count;
    mesh.nNodes    = size(nodes, 1);
    mesh.divisions = n;
    mesh.spacing   = h;

end
function mesh = square_ring_mesh(model, n, idx)
    % Walk counterclockwise around each square, storing every corner once.
    g = model.geometry;
    nc = model.mesh.concreteLayers(idx);
    nb = model.mesh.brickLayers(idx);
    inside = linspace(g.openingSide, g.interfaceSide, nc+1);
    outside = linspace(g.interfaceSide, g.outerSide, nb+1);
    widths = [inside, outside(2:end)];
    u = (0:n-1)'/n;
    perimeter = [u, 0*u; ones(n,1), u; 1-u, ones(n,1); 0*u, 1-u] - 0.5;
    P = 4*n;
    layers = nc + nb;
    mesh.nNodes = P*(layers+1);
    mesh.nElements = P*layers;
    mesh.nodes = zeros(mesh.nNodes,2);
    mesh.elements = zeros(mesh.nElements,4);
    current = (1:P)';
    next = [current(2:end); 1];
    for j = 0:layers
        mesh.nodes(j*P+current,:) = g.outerSide/2 + widths(j+1)*perimeter;
        if j < layers
            mesh.elements(j*P+current,:) = j*P + [current, P+current, P+next, next];
        end
    end
    mesh.materialID = [repmat(model.material.concreteID,P*nc,1);
                       repmat(model.material.brickID,P*nb,1)];
    mesh.innerNodes = current;
    mesh.outerNodes = layers*P + current;
    mesh.freeNodes = (P+1:mesh.nNodes)';
    mesh.outerEdges = [(layers-1)*P+current, 2*ones(P,1), ...
                       layers*P+current, layers*P+next];
    mesh.elementCenters = zeros(mesh.nElements,2);
    for j = 1:4
        mesh.elementCenters = mesh.elementCenters + mesh.nodes(mesh.elements(:,j),:)/4;
    end
    mesh.divisions = n;
    mesh.spacing = g.outerSide/n; % Spacing along the outer boundary.
end
