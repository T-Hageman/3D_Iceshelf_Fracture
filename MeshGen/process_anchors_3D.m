function mesh = process_anchors_3D(mesh)

    %% Boundary groups and elements
    fprintf("Processing nodes and elements...\n");
    t = tic;
    mesh = Create_NodeGroups(mesh);
    fprintf("\tNode groups created in %.2f seconds\n", toc(t));

    fprintf("Creating boundary elements...\n");
    t = tic;
    mesh = Create_BoundaryElements(mesh);
    fprintf("\tBoundary elements created in %.2f seconds\n", toc(t));

    t = tic;
    fprintf("Performing Bezier extraction on boundary elements...\n");
    mesh = Bezier_Extract_Boundary(mesh);
    fprintf("\tBoundary elements created in %.2f seconds\n", toc(t));

    t = tic;
    fprintf("Creating combined exterior group...\n");
    mesh = Create_ExteriorGroup(mesh);
    fprintf("\tExterior group created in %.2f seconds\n", toc(t));

    %% Interior elements
    t = tic;
    fprintf("Creating interior elements...\n");
    mesh = Create_InteriorElements(mesh);
    fprintf("\tInterior elements created in %.2f seconds\n", toc(t));

    t = tic;
    fprintf("Performing Bezier extraction on interior elements...\n");
    mesh = Bezier_Extract_Interior(mesh);
    fprintf("\tInterior elements created in %.2f seconds\n", toc(t));

end

function mesh = Create_NodeGroups(mesh)
    Nodes = mesh.Nodes;

    min_x = min(Nodes(:,1));
    min_y = min(Nodes(:,2));
    min_z = min(Nodes(:,3));
    max_x = max(Nodes(:,1));
    max_y = max(Nodes(:,2));
    max_z = max(Nodes(:,3));

    %interior nodes
    mesh.nodegroups{1}.name = "Interior";
    mesh.nodegroups{1}.nodes= 1:1:length(Nodes);

    %bottom, z=0
    mesh.nodegroups{2}.name = "Bottom";
    mesh.nodegroups{2}.nodes= sort(find(Nodes(:,3)==min_z));

    %top, z=LZ
    mesh.nodegroups{3}.name = "Top";
    mesh.nodegroups{3}.nodes= sort(find(Nodes(:,3)==max_z));

    %Front, x=0
    mesh.nodegroups{4}.name = "Front";
    mesh.nodegroups{4}.nodes= sort(find(Nodes(:,1)==min_x));

    %Back, x=LX
    mesh.nodegroups{5}.name = "Back";
    mesh.nodegroups{5}.nodes= sort(find(Nodes(:,1)==max_x));

    %Left, y=0
    mesh.nodegroups{6}.name = "Left";
    mesh.nodegroups{6}.nodes= sort(find(Nodes(:,2)==min_y));

    %Right, y=LY
    mesh.nodegroups{7}.name = "Right";
    mesh.nodegroups{7}.nodes= sort(find(Nodes(:,2)==max_y));
    
end

function mesh = Create_BoundaryElements(mesh)
    for eg=2:length(mesh.nodegroups)
        [Elements, Element_Spans] = SortNodesToBoundaryElement(mesh, mesh.nodegroups{eg}.nodes);
        
        % Store the elements in the mesh structure
        groupName = mesh.nodegroups{eg}.name;
        mesh.elementgroups{eg}.name = groupName;
        mesh.elementgroups{eg}.type = "NURBS3_Plane"+string(mesh.p);
        mesh.elementgroups{eg}.elements = Elements;
        mesh.elementgroups{eg}.element_spans = Element_Spans;
        
        fprintf('\tCreated %d elements for %s boundary\n', length(Elements), groupName);
    end
end

function [Elements, Element_Spans] = SortNodesToBoundaryElement(mesh, Nodes)
    Elements = [];
    Element_Spans = [];
    
    if isempty(Nodes)
        return;
    end
    
    % Get the physical coordinates of the boundary nodes
    BoundaryCoords = mesh.Nodes(Nodes, :);
    
    % Determine which face this boundary represents
    % Check if nodes lie on a constant x, y, or z plane
    tol = 1e-10;
    
    % Check for constant x (Front/Back faces)
    if abs(max(BoundaryCoords(:,1)) - min(BoundaryCoords(:,1))) < tol
        % Constant x face - create 2D elements in y-z plane using knot vectors
        [Elements, Element_Spans_2D] = createTSplineBoundaryElements(mesh, Nodes, 'x');
        % Convert to 6D format: [x1, x2, y1, y2, z1, z2]
        Element_Spans = zeros(size(Element_Spans_2D, 1), 6);
        Element_Spans(:,1:2) = min(BoundaryCoords(:,1))/mesh.Lx;  % constant x
        Element_Spans(:,3:4) = Element_Spans_2D(:,1:2);          % y spans
        Element_Spans(:,5:6) = Element_Spans_2D(:,3:4);          % z spans
        
    % Check for constant y (Left/Right faces)  
    elseif abs(max(BoundaryCoords(:,2)) - min(BoundaryCoords(:,2))) < tol
        % Constant y face - create 2D elements in x-z plane using knot vectors
        [Elements, Element_Spans_2D] = createTSplineBoundaryElements(mesh, Nodes, 'y');
        % Convert to 6D format: [x1, x2, y1, y2, z1, z2]
        Element_Spans = zeros(size(Element_Spans_2D, 1), 6);
        Element_Spans(:,1:2) = Element_Spans_2D(:,1:2);          % x spans
        Element_Spans(:,3:4) = min(BoundaryCoords(:,2))/mesh.Ly;  % constant y
        Element_Spans(:,5:6) = Element_Spans_2D(:,3:4);          % z spans
        
    % Check for constant z (Bottom/Top faces)
    elseif abs(max(BoundaryCoords(:,3)) - min(BoundaryCoords(:,3))) < tol
        % Constant z face - create 2D elements in x-y plane using knot vectors
        [Elements, Element_Spans_2D] = createTSplineBoundaryElements(mesh, Nodes, 'z');
        % Convert to 6D format: [x1, x2, y1, y2, z1, z2]
        Element_Spans = zeros(size(Element_Spans_2D, 1), 6);
        Element_Spans(:,1:2) = Element_Spans_2D(:,1:2);          % x spans
        Element_Spans(:,3:4) = Element_Spans_2D(:,3:4);          % y spans
        Element_Spans(:,5:6) = min(BoundaryCoords(:,3))/mesh.Lz;  % constant z
    else
        warning('Boundary nodes do not lie on a constant coordinate plane');
    end
end

function [Elements, Element_Spans] = createTSplineBoundaryElements(mesh, Nodes, constantDir)
    % Split knot ranges for all nodes
    if constantDir == 'x'
        knotIndices1 = mesh.knot_ind_y(Nodes, :);
        knotIndices2 = mesh.knot_ind_z(Nodes, :);

        knot_Parametric1 = mesh.knot_par_y(Nodes,:);
        knot_Parametric2 = mesh.knot_par_z(Nodes,:);
    elseif constantDir == 'y'
        knotIndices1 = mesh.knot_ind_x(Nodes, :);
        knotIndices2 = mesh.knot_ind_z(Nodes, :);
 
        knot_Parametric1 = mesh.knot_par_x(Nodes,:);
        knot_Parametric2 = mesh.knot_par_z(Nodes,:);
    elseif constantDir == 'z'
        knotIndices1 = mesh.knot_ind_x(Nodes, :);
        knotIndices2 = mesh.knot_ind_y(Nodes, :);

        knot_Parametric1 = mesh.knot_par_x(Nodes,:);
        knot_Parametric2 = mesh.knot_par_y(Nodes,:);
    end

    % Hash map for fast element lookup - O(1) instead of O(n)
    element_map = containers.Map('KeyType', 'char', 'ValueType', 'int32');
    
    % Parallel processing approach for boundary elements
    n_nodes = length(Nodes);
    node_elements = cell(n_nodes, 1);
    node_coords = cell(n_nodes, 1);
    
    parfor n=1:n_nodes
        local_elements = [];
        local_coords = [];
        
        for ix=1:length(knot_Parametric1(n,:))-1
            for iy=1:length(knot_Parametric2(n,:))-1
                span_X = knot_Parametric1(n,ix:ix+1);
                span_Y = knot_Parametric2(n,iy:iy+1);

                if (span_X(1) == span_X(2)) || (span_Y(1) == span_Y(2))
                    continue; % Skip zero-length spans
                end

                EL_New = [span_X, span_Y];
                
                % Store element coordinates and associated node
                local_coords = [local_coords; EL_New];
                local_elements = [local_elements; Nodes(n)];
            end
        end
        
        % Store results for this node
        node_coords{n} = local_coords;
        node_elements{n} = local_elements;
    end
    
    % Pre-calculate total size for efficient memory allocation
    total_elements = 0;
    for n = 1:n_nodes
        if ~isempty(node_coords{n})
            total_elements = total_elements + size(node_coords{n}, 1);
        end
    end
    
    % Pre-allocate arrays with exact size - much faster than dynamic concatenation
    all_coords = zeros(total_elements, 4);
    all_node_ids = zeros(total_elements, 1);
    
    % Fill pre-allocated arrays
    current_idx = 1;
    for n = 1:n_nodes
        if ~isempty(node_coords{n})
            num_elements = size(node_coords{n}, 1);
            end_idx = current_idx + num_elements - 1;
            
            all_coords(current_idx:end_idx, :) = node_coords{n};
            all_node_ids(current_idx:end_idx) = node_elements{n};
            
            current_idx = end_idx + 1;
        end
    end
    
    % Now group elements with identical coordinates using hash map (sequential)
    max_possible_elements = size(all_coords, 1);
    EL_Corners = zeros(max_possible_elements, 4);
    EL_Nodes = zeros(max_possible_elements, 20);
    n_elems = 0;
    
    for i = 1:size(all_coords, 1)
        EL_New = all_coords(i, :);
        node_id = all_node_ids(i);
        
        % Create unique string key for hash map lookup
        element_key = sprintf('%.12f_%.12f_%.12f_%.12f', EL_New(1), EL_New(2), EL_New(3), EL_New(4));
        
        if isKey(element_map, element_key)
            % Element exists - add node to existing element
            idx = element_map(element_key);
            eid = find(EL_Nodes(idx,:) == 0, 1);
            if (isempty(eid))
                % Expand columns if needed (double the size)
                current_cols = size(EL_Nodes, 2);
                EL_Nodes = [EL_Nodes, zeros(size(EL_Nodes, 1), current_cols)];
                eid = current_cols + 1;
            end
            EL_Nodes(idx, eid) = node_id;
        else
            % New element - create entry
            n_elems = n_elems + 1;
            
            % Expand rows if needed (double the size)
            if n_elems > size(EL_Corners, 1)
                current_rows = size(EL_Corners, 1);
                EL_Corners = [EL_Corners; zeros(current_rows, size(EL_Corners, 2))];
                EL_Nodes = [EL_Nodes; zeros(current_rows, size(EL_Nodes, 2))];
            end
            
            EL_Corners(n_elems,:) = EL_New;
            EL_Nodes(n_elems,1) = node_id;
            element_map(element_key) = n_elems;  % Store index in hash map
        end
    end
    
    % Trim unused pre-allocated space
    EL_Corners = EL_Corners(1:n_elems, :);
    EL_Nodes = EL_Nodes(1:n_elems, :);

    %%% Detect and handle T-junctions here - Optimized O(n log n) approach
    tol = 1e-12;
    elementsToDelete = [];
    
    if size(EL_Corners, 1) > 1
        % Calculate element areas for sorting (larger elements first)
        areas = (EL_Corners(:,2) - EL_Corners(:,1)) .* (EL_Corners(:,4) - EL_Corners(:,3));
        [~, sort_idx] = sort(areas, 'descend');
        
        % Sort elements by area (largest first)  
        EL_Corners_sorted = EL_Corners(sort_idx, :);
        % EL_Nodes_sorted = EL_Nodes(sort_idx, :);  % Not needed for algorithm
        
        % For each smaller element, check if any larger element contains it
        for j = 2:size(EL_Corners_sorted, 1)  % Start from second element
            elem_j = EL_Corners_sorted(j, :);
            original_j = sort_idx(j);
            
            % Only check against larger elements (indices 1 to j-1)
            for i = 1:j-1
                elem_i = EL_Corners_sorted(i, :);
                original_i = sort_idx(i);
                
                % Check if element i contains element j
                if (elem_i(1) <= elem_j(1) + tol && elem_i(2) >= elem_j(2) - tol && ...
                    elem_i(3) <= elem_j(3) + tol && elem_i(4) >= elem_j(4) - tol && ...
                    ~isequal(elem_i, elem_j)) % Not the same element
                    
                    % Element i (larger) contains element j (smaller)
                    % Add nodes from larger element i to smaller element j
                    nodes_i = EL_Nodes(original_i, EL_Nodes(original_i, :) ~= 0);
                    
                    % Find available slots in element j or expand if needed
                    for node_idx = 1:length(nodes_i)
                        node_to_add = nodes_i(node_idx);
                        
                        % Check if node already exists in element j
                        if ~ismember(node_to_add, EL_Nodes(original_j, :))
                            % Find first available slot
                            empty_slot = find(EL_Nodes(original_j, :) == 0, 1);
                            if isempty(empty_slot)
                                % Expand the matrix if needed
                                EL_Nodes = [EL_Nodes, zeros(size(EL_Nodes, 1), 1)];
                                empty_slot = size(EL_Nodes, 2);
                            end
                            EL_Nodes(original_j, empty_slot) = node_to_add;
                        end
                    end
                    
                    % Mark larger element i for deletion
                    elementsToDelete = [elementsToDelete, original_i];
                    break; % Found containing element, no need to check others
                end
            end
        end
    end
    
    % Efficient element deletion using logical indexing
    elementsToDelete = unique(elementsToDelete);
    if ~isempty(elementsToDelete)
        keepElements = true(size(EL_Corners, 1), 1);
        keepElements(elementsToDelete) = false;
        EL_Corners = EL_Corners(keepElements, :);
        EL_Nodes = EL_Nodes(keepElements, :);
    end

    %%% sort nodes (row-by-row, left-to-right)
    % For each element, sort nodes based on their position in the parameter space
    for el = 1:size(EL_Nodes, 1)
        element_nodes = EL_Nodes(el, EL_Nodes(el, :) ~= 0);
        
        if length(element_nodes) > 1
            % Get parametric coordinates for sorting
            node_coords = [];
            for n = 1:length(element_nodes)
                node_id = element_nodes(n);
                node_idx = find(Nodes == node_id);
                
                if constantDir == 'x'
                    % Sort by y, then z
                    y_coord = mean(knotIndices1(node_idx, :));
                    z_coord = mean(knotIndices2(node_idx, :));
                    node_coords = [node_coords; y_coord, z_coord, node_id];
                elseif constantDir == 'y'
                    % Sort by x, then z
                    x_coord = mean(knotIndices1(node_idx, :));
                    z_coord = mean(knotIndices2(node_idx, :));
                    node_coords = [node_coords; x_coord, z_coord, node_id];
                elseif constantDir == 'z'
                    % Sort by x, then y
                    x_coord = mean(knotIndices1(node_idx, :));
                    y_coord = mean(knotIndices2(node_idx, :));
                    node_coords = [node_coords; x_coord, y_coord, node_id];
                end
            end
            
            % Sort by first coordinate, then by second coordinate
            [~, sort_idx] = sortrows(node_coords, [1, 2]);
            sorted_nodes = node_coords(sort_idx, 3);
            
            % Update the element with sorted nodes
            EL_Nodes(el, 1:length(sorted_nodes)) = sorted_nodes;
            % Clear remaining slots
            if length(sorted_nodes) < size(EL_Nodes, 2)
                EL_Nodes(el, length(sorted_nodes)+1:end) = 0;
            end

            % figure(30)
            % clf
            % hold on;
            % plot(node_coords(:,1), node_coords(:,2), 'o');
            % text(node_coords(:,1), node_coords(:,2), string(1:length(node_coords)), 'VerticalAlignment','bottom','HorizontalAlignment','right');
        end
    end

    % Trim trailing zeros from element arrays
    if ~isempty(EL_Nodes)
        % Find the maximum number of non-zero entries across all elements
        max_nodes = 0;
        for el = 1:size(EL_Nodes, 1)
            non_zero_count = sum(EL_Nodes(el, :) ~= 0);
            max_nodes = max(max_nodes, non_zero_count);
        end
        % Trim to remove unused columns
        if max_nodes > 0 && max_nodes < size(EL_Nodes, 2)
            EL_Nodes = EL_Nodes(:, 1:max_nodes);
        end
    end

    Elements = EL_Nodes;
    Element_Spans = EL_Corners;
end

function mesh = Bezier_Extract_Boundary(mesh)
    for eg=2:length(mesh.elementgroups)
        nElems = size(mesh.elementgroups{eg}.elements,1);
        BE = zeros(nElems, (mesh.p+1)^2, (mesh.p+1)^2);
        p=mesh.p;

        % Determine the constant direction based on element spans
        % All boundary spans are now in 6D format [x1,x2,y1,y2,z1,z2]
        first_span = mesh.elementgroups{eg}.element_spans(1,:);
        
        if abs(first_span(1) - first_span(2)) < 1e-12
            dir = 'x'; % x-plane (constant x)
        elseif abs(first_span(3) - first_span(4)) < 1e-12
            dir = 'y'; % y-plane (constant y)
        elseif abs(first_span(5) - first_span(6)) < 1e-12
            dir = 'z'; % z-plane (constant z)
        else
            error('Cannot determine boundary plane direction from spans');
        end

        ESPAN = mesh.elementgroups{eg}.element_spans;
        ELEMS = mesh.elementgroups{eg}.elements;
        kx = mesh.knot_par_x;
        ky = mesh.knot_par_y;
        kz = mesh.knot_par_z;

        parfor e=1:nElems
            Span = ESPAN(e,:);
            nodes = ELEMS(e,:);

            B = zeros((p+1)^2, (p+1)^2);
            for cp=1:length(nodes)
                if strcmp(dir, 'x')
                    % Constant x face - use y-z spans
                    SpanX = [Span(3) Span(4)];  % y-direction
                    SpanY = [Span(5) Span(6)];  % z-direction
                    knot = [ky(nodes(cp),:); kz(nodes(cp),:)];
                elseif strcmp(dir, 'y')
                    % Constant y face - use x-z spans
                    SpanX = [Span(1) Span(2)];  % x-direction
                    SpanY = [Span(5) Span(6)];  % z-direction
                    knot = [kx(nodes(cp),:); kz(nodes(cp),:)];
                else  % dir == 'z'
                    % Constant z face - use x-y spans
                    SpanX = [Span(1) Span(2)];  % x-direction
                    SpanY = [Span(3) Span(4)];  % y-direction
                    knot = [kx(nodes(cp),:); ky(nodes(cp),:)];
                end
                
                B(cp,:) = Bezier_2D(knot, SpanX, SpanY, p);
            end
            BE(e,:,:) = B;
        end
        mesh.elementgroups{eg}.bezier = BE;
    end
end

function mesh = Create_ExteriorGroup(mesh)
    % Combine all boundary element groups into a single "Exterior" group
    % This assumes boundary groups are in elementgroups{2} through elementgroups{end}
    
    if length(mesh.elementgroups) < 2
        warning('No boundary element groups found to combine');
        return;
    end
    
    % Initialize combined arrays
    combined_elements = [];
    combined_spans = [];
    combined_bezier = [];
    
    % Get the polynomial order
    p = mesh.p;
    
    % Combine all boundary groups (starting from index 2, as index 1 is Interior)
    total_elements = 0;
    for eg = 2:length(mesh.elementgroups)
        if ~isempty(mesh.elementgroups{eg}.elements)
            num_elems = size(mesh.elementgroups{eg}.elements, 1);
            
            % Combine elements
            combined_elements = [combined_elements; mesh.elementgroups{eg}.elements];
            
            % Combine element spans
            combined_spans = [combined_spans; mesh.elementgroups{eg}.element_spans];
            
            % Combine Bezier extraction matrices
            if isfield(mesh.elementgroups{eg}, 'bezier') && ~isempty(mesh.elementgroups{eg}.bezier)
                current_bezier = mesh.elementgroups{eg}.bezier;
                if isempty(combined_bezier)
                    combined_bezier = current_bezier;
                else
                    combined_bezier = cat(1, combined_bezier, current_bezier);
                end
            end
            
            total_elements = total_elements + num_elems;
        end
    end
    
    % Add the combined exterior group as a new element group
    next_index = length(mesh.elementgroups) + 1;
    mesh.elementgroups{next_index}.name = "Exterior";
    mesh.elementgroups{next_index}.type = "NURBS3_Plane" + string(p);
    mesh.elementgroups{next_index}.elements = combined_elements;
    mesh.elementgroups{next_index}.element_spans = combined_spans;
    mesh.elementgroups{next_index}.bezier = combined_bezier;
    
    % Also add a corresponding node group that contains all boundary nodes
    exterior_nodes = [];
    for ng = 2:length(mesh.nodegroups) % Skip Interior nodegroup (index 1)
        exterior_nodes = [exterior_nodes; mesh.nodegroups{ng}.nodes(:)];
    end
    
    % Remove duplicates and sort
    exterior_nodes = sort(unique(exterior_nodes));
    
    % Add the exterior node group
    mesh.nodegroups{end+1}.name = "Exterior";
    mesh.nodegroups{end}.nodes = exterior_nodes;
    
    fprintf('\tCombined %d elements from %d boundary groups into Exterior group\n', ...
            total_elements, length(mesh.elementgroups) - 2);
    fprintf('\tExterior node group contains %d unique nodes\n', length(exterior_nodes));
end

function mesh = Create_InteriorElements(mesh)
    % Create interior elements using all nodes
    AllNodes = 1:length(mesh.Nodes);
    
    [Elements, Element_Spans] = SortNodesToInteriorElement(mesh, AllNodes);
    
    % Store the elements in the mesh structure
    mesh.elementgroups{1}.name = "Interior";
    mesh.elementgroups{1}.type = "NURBS3_Cube"+string(mesh.p);
    mesh.elementgroups{1}.elements = Elements;
    mesh.elementgroups{1}.element_spans = Element_Spans;
    
    fprintf('\tCreated %d interior elements\n', size(Elements, 1));
end

function [Elements, Element_Spans] = SortNodesToInteriorElement(mesh, Nodes)
    p = mesh.p;
    tic

    % Get parametric knot vectors for all nodes
    knot_Parametric_x = mesh.knot_par_x(Nodes, :);
    knot_Parametric_y = mesh.knot_par_y(Nodes, :);
    knot_Parametric_z = mesh.knot_par_z(Nodes, :);
    
    % Generate 3D elements from all node knot spans - Parallel processing approach
    n_nodes = length(Nodes);
    
    % Pre-allocate cell arrays for parallel processing
    node_elements = cell(n_nodes, 1);
    node_coords = cell(n_nodes, 1);
    
    % Process nodes in parallel - each worker generates elements for its subset of nodes
    total_elements = 0;
    parfor n = 1:n_nodes
        local_elements = [];
        local_coords = [];
        
        for ix = 1:length(knot_Parametric_x(n,:))-1
            for iy = 1:length(knot_Parametric_y(n,:))-1
                for iz = 1:length(knot_Parametric_z(n,:))-1
                    span_X = knot_Parametric_x(n, ix:ix+1);
                    span_Y = knot_Parametric_y(n, iy:iy+1);
                    span_Z = knot_Parametric_z(n, iz:iz+1);
                    
                    % Skip zero-length spans
                    if (span_X(1) == span_X(2)) || (span_Y(1) == span_Y(2)) || (span_Z(1) == span_Z(2))
                        continue;
                    end
                    
                    EL_New = [span_X, span_Y, span_Z]; % [x1, x2, y1, y2, z1, z2]
                    
                    % Store element coordinates and associated node
                    local_coords = [local_coords; EL_New];
                    local_elements = [local_elements; Nodes(n)];
                end
            end
        end
        
        % Store results for this node
        node_coords{n} = local_coords;
        node_elements{n} = local_elements;

        total_elements = total_elements + size(node_coords{n}, 1);
    end
    
    fprintf('\tGenerated local elements in %.2f seconds\n', toc);
    tic
    
    % Pre-allocate arrays with exact size - much faster than dynamic concatenation
    all_coords = zeros(total_elements, 6);
    all_node_ids = zeros(total_elements, 1);
    
    % Fill pre-allocated arrays
    current_idx = 1;
    for n = 1:n_nodes
        if ~isempty(node_coords{n})
            num_elements = size(node_coords{n}, 1);
            end_idx = current_idx + num_elements - 1;
            
            all_coords(current_idx:end_idx, :) = node_coords{n};
            all_node_ids(current_idx:end_idx) = node_elements{n};
            
            current_idx = end_idx + 1;
        end
    end

    fprintf('\tCombined local elements in %.2f seconds\n', toc);
    tic
    
    % Now group elements with identical coordinates using hash map (sequential)
    element_map = containers.Map('KeyType', 'char', 'ValueType', 'int32');
    max_possible_elements = size(all_coords, 1);
    EL_Corners = zeros(max_possible_elements, 6);
    EL_Nodes = zeros(max_possible_elements, (p+1)^3);
    n_elems = 0;
    
    for i = 1:size(all_coords, 1)
        EL_New = all_coords(i, :);
        node_id = all_node_ids(i);
        
        % Create unique string key for hash map lookup
        element_key = sprintf('%.12f_%.12f_%.12f_%.12f_%.12f_%.12f', ...
                            EL_New(1), EL_New(2), EL_New(3), EL_New(4), EL_New(5), EL_New(6));
        
        if isKey(element_map, element_key)
            % Element exists - add node to existing element
            idx = element_map(element_key);
            eid = find(EL_Nodes(idx, :) == 0, 1);
            if isempty(eid)
                % Expand columns if needed (double the size)
                current_cols = size(EL_Nodes, 2);
                EL_Nodes = [EL_Nodes, zeros(size(EL_Nodes, 1), current_cols)];
                eid = current_cols + 1;
            end
            EL_Nodes(idx, eid) = node_id;
        else
            % New element - create entry
            n_elems = n_elems + 1;
            
            % Expand rows if needed (double the size)
            if n_elems > size(EL_Corners, 1)
                current_rows = size(EL_Corners, 1);
                EL_Corners = [EL_Corners; zeros(current_rows, size(EL_Corners, 2))];
                EL_Nodes = [EL_Nodes; zeros(current_rows, size(EL_Nodes, 2))];
            end
            
            EL_Corners(n_elems, :) = EL_New;
            EL_Nodes(n_elems, 1) = node_id;
            element_map(element_key) = n_elems;  % Store index in hash map
        end
    end
    
    % Trim unused pre-allocated space
    EL_Corners = EL_Corners(1:n_elems, :);
    EL_Nodes = EL_Nodes(1:n_elems, :);
    
    fprintf('\tGrouped elements in %.2f seconds\n', toc);
    tic

    %%% Detect and handle T-junctions for 3D elements - Optimized O(n log n) approach
    tol = 1e-12;
    elementsToDelete = [];
    
    if size(EL_Corners, 1) > 1
        % Calculate element volumes for sorting (larger elements first)
        volumes = (EL_Corners(:,2) - EL_Corners(:,1)) .* ...
                  (EL_Corners(:,4) - EL_Corners(:,3)) .* ...
                  (EL_Corners(:,6) - EL_Corners(:,5));
        [~, sort_idx] = sort(volumes, 'descend');
        
        % Sort elements by volume (largest first)
        EL_Corners_sorted = EL_Corners(sort_idx, :);
        % EL_Nodes_sorted = EL_Nodes(sort_idx, :);  % Not needed for algorithm
        
        % For each smaller element, check if any larger element contains it
        for j = 2:size(EL_Corners_sorted, 1)  % Start from second element
            elem_j = EL_Corners_sorted(j, :);
            original_j = sort_idx(j);
            
            % Only check against larger elements (indices 1 to j-1)
            for i = 1:j-1
                elem_i = EL_Corners_sorted(i, :);
                original_i = sort_idx(i);
                
                % Check if element i contains element j
                if (elem_i(1) <= elem_j(1) + tol && elem_i(2) >= elem_j(2) - tol && ...
                    elem_i(3) <= elem_j(3) + tol && elem_i(4) >= elem_j(4) - tol && ...
                    elem_i(5) <= elem_j(5) + tol && elem_i(6) >= elem_j(6) - tol && ...
                    ~isequal(elem_i, elem_j)) % Not the same element
                    
                    % Element i (larger) contains element j (smaller)
                    % Add nodes from larger element i to smaller element j
                    nodes_i = EL_Nodes(original_i, EL_Nodes(original_i, :) ~= 0);
                    
                    % Find available slots in element j or expand if needed
                    for node_idx = 1:length(nodes_i)
                        node_to_add = nodes_i(node_idx);
                        
                        % Check if node already exists in element j
                        if ~ismember(node_to_add, EL_Nodes(original_j, :))
                            % Find first available slot
                            empty_slot = find(EL_Nodes(original_j, :) == 0, 1);
                            if isempty(empty_slot)
                                % Expand the matrix if needed
                                EL_Nodes = [EL_Nodes, zeros(size(EL_Nodes, 1), 1)];
                                empty_slot = size(EL_Nodes, 2);
                            end
                            EL_Nodes(original_j, empty_slot) = node_to_add;
                        end
                    end
                    
                    % Mark larger element i for deletion
                    elementsToDelete = [elementsToDelete, original_i];
                    break; % Found containing element, no need to check others
                end
            end
        end
    end
    
    % Efficient element deletion using logical indexing
    elementsToDelete = unique(elementsToDelete);
    if ~isempty(elementsToDelete)
        keepElements = true(size(EL_Corners, 1), 1);
        keepElements(elementsToDelete) = false;
        EL_Corners = EL_Corners(keepElements, :);
        EL_Nodes = EL_Nodes(keepElements, :);
    end
    
    fprintf('\tHandled T-junctions in %.2f seconds\n', toc);
    tic

    %%% Sort nodes in 3D (z-planes, then y-rows, then x-columns)
    kx = mesh.knot_ind_x;
    ky = mesh.knot_ind_y;
    kz = mesh.knot_ind_z;
    parfor el = 1:size(EL_Nodes, 1)
        element_nodes = EL_Nodes(el, :);
        
        if length(element_nodes) > 1
            % Get parametric coordinates for sorting
            node_coords = [];
            for n = 1:length(element_nodes)
                node_id = element_nodes(n);
                node_idx = find(Nodes == node_id);
                
                % Sort by x, then y, then z
                x_coord = mean(kx(node_idx, :));
                y_coord = mean(ky(node_idx, :));
                z_coord = mean(kz(node_idx, :));
                node_coords = [node_coords; x_coord, y_coord, z_coord, node_id];
            end
            
            % Sort by x-coordinate first, then y, then z
            [~, sort_idx] = sortrows(node_coords, [1, 2, 3]);
            sorted_nodes = node_coords(sort_idx, 4);
            
            % Update the element with sorted nodes
            EL_Nodes(el, :) = sorted_nodes;
            % Clear remaining slots
            % if length(sorted_nodes) < size(EL_Nodes, 2)
            %     EL_Nodes(el, length(sorted_nodes)+1:end) = 0;
            % end
        end

        % if (el>4*512)
        %     figure(31)
        %     clf
        %     plot3(node_coords(:,1), node_coords(:,2), node_coords(:,3), 'o');
        %     text(node_coords(:,1), node_coords(:,2), node_coords(:,3), string(1:length(node_coords)), 'VerticalAlignment','bottom','HorizontalAlignment','right');
        % end

    end
    fprintf('\tSorted Nodes in %.2f seconds\n', toc);
    
    Elements = EL_Nodes;
    Element_Spans = EL_Corners;
end

function mesh = Bezier_Extract_Interior(mesh)
    nElems = size(mesh.elementgroups{1}.elements,1);
    BE = zeros(nElems, (mesh.p+1)^3, (mesh.p+1)^3);
    p = mesh.p;

    ESPAN = mesh.elementgroups{1}.element_spans;
    ELEM = mesh.elementgroups{1}.elements;
    kx = mesh.knot_par_x;
    ky = mesh.knot_par_y;
    kz = mesh.knot_par_z;

    parfor e=1:nElems
        Span = ESPAN(e,:);
        nodes = ELEM(e,:);

        B = zeros((p+1)^3, (p+1)^3);
        for cp=1:length(nodes)
            SpanX = [Span(1) Span(2)];
            SpanY = [Span(3) Span(4)];
            SpanZ = [Span(5) Span(6)];
            knot = [kx(nodes(cp),:); ky(nodes(cp),:); kz(nodes(cp),:)];
            
            B(cp,:) = Bezier_3D(knot, SpanX, SpanY, SpanZ, p);
        end
        BE(e,:,:) = B;
    end
    mesh.elementgroups{1}.bezier = BE;
end

function bez = Bezier_3D(knot, interval_x, interval_y, interval_z, p)
    %% 2D bezier extractor on a per function, per interval basiS
    bez = zeros((p+1)^3,1);
	knot_x = knot(1,:);
	knot_y = knot(2,:);
    knot_z = knot(3,:);
    
    xmin = find(knot_x==interval_x(1));
    xmax = find(knot_x==interval_x(2));
    ymin = find(knot_y==interval_y(1));
    ymax = find(knot_y==interval_y(2));
    zmin = find(knot_z==interval_z(1));
    zmax = find(knot_z==interval_z(2));

    if (length(xmin)<1 || length(xmax)<1)
        if (isempty(xmin))
           x_add = interval_x(1);
        else
           x_add = interval_x(2); 
        end
        
        Nb1 = spmak(knot_x, 1);
        Nb2 = fnrfn(Nb1, x_add);
        
        rat = Nb2.coefs;
        knot_app = Nb2.knots;
        
        C_x1 = be_1D(knot_app(1:p+2), interval_x, p);
        C_x2 = be_1D(knot_app(2:p+3), interval_x, p);
        C_x = C_x1.*rat(1) + C_x2.*rat(2);
    else
        C_x = be_1D(knot_x, interval_x, p);
    end
    if (length(ymin)<1 || length(ymax)<1)
        if (isempty(ymin))
           y_add = interval_y(1);
        else
           y_add = interval_y(2); 
        end
        
        Nb1 = spmak(knot_y, 1);
        Nb2 = fnrfn(Nb1, y_add);
        
        rat = Nb2.coefs;
        knot_app = Nb2.knots;
        
        C_y1 = be_1D(knot_app(1:p+2), interval_y, p);
        C_y2 = be_1D(knot_app(2:p+3), interval_y, p);
        C_y = C_y1.*rat(1) + C_y2.*rat(2);
    else 
        C_y = be_1D(knot_y, interval_y, p);
    end
    if (length(zmin)<1 || length(zmax)<1)
        if (isempty(zmin))
           z_add = interval_z(1);
        else
           z_add = interval_z(2); 
        end
        
        Nb1 = spmak(knot_z, 1);
        Nb2 = fnrfn(Nb1, z_add);
        
        rat = Nb2.coefs;
        knot_app = Nb2.knots;
        
        C_z1 = be_1D(knot_app(1:p+2), interval_z, p);
        C_z2 = be_1D(knot_app(2:p+3), interval_z, p);
        C_z = C_z1.*rat(1) + C_z2.*rat(2);
    else
        C_z = be_1D(knot_z, interval_z, p);
    end
    
    b=0;
    for k=1:p+1
        for j=1:p+1
            for i=1:p+1
                b=b+1;
                bez(b) = C_x(i)*C_y(j)*C_z(k);
            end
        end
    end
    

end

function bez = Bezier_2D(knot, interval_x, interval_y, p)
    %% 2D bezier extractor on a per function, per interval basiS
    bez = zeros((p+1)^2,1);
	knot_x = knot(1,:);
	knot_y = knot(2,:);
    
    xmin = find(knot_x==interval_x(1));
    xmax = find(knot_x==interval_x(2));
    ymin = find(knot_y==interval_y(1));
    ymax = find(knot_y==interval_y(2));
    
    if (length(xmin)<1 || length(xmax)<1)
        if (isempty(xmin))
           x_add = interval_x(1);
        else
           x_add = interval_x(2); 
        end
        
        Nb1 = spmak(knot_x, 1);
        Nb2 = fnrfn(Nb1, x_add);
        
        rat = Nb2.coefs;
        knot_app = Nb2.knots;
        
        C_x1 = be_1D(knot_app(1:p+2), interval_x, p);
        C_x2 = be_1D(knot_app(2:p+3), interval_x, p);
        C_x = C_x1.*rat(1) + C_x2.*rat(2);
    else
        C_x = be_1D(knot_x, interval_x, p);
    end

    if (length(ymin)<1 || length(ymax)<1)
        if (isempty(ymin))
           y_add = interval_y(1);
        else
           y_add = interval_y(2); 
        end
        
        Nb1 = spmak(knot_y, 1);
        Nb2 = fnrfn(Nb1, y_add);
        
        rat = Nb2.coefs;
        knot_app = Nb2.knots;
        
        C_y1 = be_1D(knot_app(1:p+2), interval_y, p);
        C_y2 = be_1D(knot_app(2:p+3), interval_y, p);
        C_y = C_y1.*rat(1) + C_y2.*rat(2);
    else 
        C_y = be_1D(knot_y, interval_y, p);
    end
    
    for j=1:p+1
        for i=1:p+1
           bez(i+(j-1)*(p+1)) = C_x(i)*C_y(j);
        end
    end
    
end

function C = be_1D(knot, interval, p)
    if (interval(1)>=knot(1) && interval(2)<=knot(end) ) %interval is within knot vector
        el_index = find(unique(knot) == interval(2));
        el_index = el_index(1) - 1;

        knot_before = knot(knot~=knot(1));
        knot_before = knot_before(knot_before<interval(2));
        repeats = length(knot_before) - length(unique(knot_before));

        pre  = find(knot == knot(1));
        post = find(knot == knot(end));
        added = 0;

        while (length(pre)<p+1)
            added = added+1;
            knot = [knot(1) knot]; %#ok<AGROW>
            pre  = find(knot == knot(1));
        end
        while (length(post)<p+1)
            knot = [knot knot(end)]; %#ok<AGROW>
            post = find(knot == knot(end));
        end

        C = bezierExtraction(knot, p);

        func_numb = (added+1)-(el_index-1)-repeats;
        C = C(func_numb,:,el_index);
    else
       C = zeros(1,p+1);
    end
end


% bezierExtraction imported from external library





