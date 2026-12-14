function diagnose_mesh(meshFile)
    % Diagnostic tool to check mesh partitioning and ghost nodes
    % Usage: diagnose_mesh('Mesh_dxMax25mm_dxMin3.125mm_nRef3_p1_2_c32.h5')
    
    fprintf('\n=== MESH DIAGNOSTIC TOOL ===\n\n');
    
    if nargin < 1
        error('Usage: diagnose_mesh(''meshfile.h5'')');
    end
    
    if ~exist(meshFile, 'file')
        error('File not found: %s', meshFile);
    end
    
    % Read basic mesh info
    nodes = h5read(meshFile, '/nodes');
    nCores = h5read(meshFile, '/NCores');
    elemGroupNames = h5read(meshFile, '/elementgroupnames');
    nodeGroupNames = h5read(meshFile, '/nodegroupnames');
    
    fprintf('Mesh file: %s\n', meshFile);
    fprintf('Total nodes: %d\n', size(nodes, 1));
    fprintf('Number of cores: %d\n', nCores);
    fprintf('Element groups: %d\n', length(elemGroupNames));
    fprintf('Node groups: %d\n\n', length(nodeGroupNames));
    
    % Check element groups
    fprintf('=== ELEMENT GROUPS ===\n');
    totalElems_p = 0;
    totalElems_u = 0;
    for i = 1:length(elemGroupNames)
        groupName = char(elemGroupNames(i));
        elements = h5read(meshFile, ['/elementgroups/' groupName]);
        nElems = size(elements, 1);
        fprintf('%3d. %-20s: %6d elements\n', i, groupName, nElems);
        
        if endsWith(groupName, '_p')
            totalElems_p = totalElems_p + nElems;
        elseif endsWith(groupName, '_u')
            totalElems_u = totalElems_u + nElems;
        end
        
        % Check for invalid node references
        maxNode = max(elements(:)) + 1; % Convert from 0-based
        if maxNode > size(nodes, 1)
            fprintf('   WARNING: Max node index %d exceeds total nodes %d\n', maxNode, size(nodes, 1));
        end
    end
    fprintf('Total _p elements: %d\n', totalElems_p);
    fprintf('Total _u elements: %d\n\n', totalElems_u);
    
    % Check partitioning
    fprintf('=== PARTITION INFO ===\n');
    for c = 0:nCores-1
        nodeRange = h5read(meshFile, sprintf('/Partition/%d/noderange', c)) + 1; % Convert to 1-based
        hasGhosts = h5read(meshFile, sprintf('/Partition/%d/Hasghosts', c));
        
        nLocalNodes = nodeRange(2) - nodeRange(1) + 1;
        
        if hasGhosts
            ghosts = h5read(meshFile, sprintf('/Partition/%d/ghosts', c)) + 1; % Convert to 1-based
            nGhosts = length(ghosts);
            
            % Check if ghosts are outside node range
            ghostsInRange = sum((ghosts >= nodeRange(1)) & (ghosts <= nodeRange(2)));
            ghostsOutRange = nGhosts - ghostsInRange;
            
            % Check if any ghost is out of bounds
            invalidGhosts = sum((ghosts < 1) | (ghosts > size(nodes, 1)));
            
            fprintf('Core %2d: Nodes [%6d-%6d] (%5d local), Ghosts: %5d', ...
                    c, nodeRange(1), nodeRange(2), nLocalNodes, nGhosts);
            
            if invalidGhosts > 0
                fprintf(' *** ERROR: %d invalid ghost nodes ***', invalidGhosts);
            end
            if ghostsInRange > 0
                fprintf(' *** WARNING: %d ghosts in local range ***', ghostsInRange);
            end
            fprintf('\n');
        else
            fprintf('Core %2d: Nodes [%6d-%6d] (%5d local), Ghosts: %5d\n', ...
                    c, nodeRange(1), nodeRange(2), nLocalNodes, 0);
        end
    end
    
    fprintf('\n=== ELEMENT GROUP PARTITIONING ===\n');
    for eg = 1:length(elemGroupNames)
        groupName = char(elemGroupNames(eg));
        fprintf('\n%s:\n', groupName);
        
        elemsOnCores = zeros(nCores, 1);
        for c = 0:nCores-1
            hasElems = h5read(meshFile, sprintf('/Partition/%d/Haselems', c));
            if hasElems(eg)
                elemRange = h5read(meshFile, sprintf('/Partition/%d/elemrange', c)) + 1; % Convert to 1-based
                nElems = elemRange(eg, 2) - elemRange(eg, 1) + 1;
                elemsOnCores(c+1) = nElems;
            end
        end
        
        % Find paired group (if exists)
        if endsWith(groupName, '_p')
            pairedName = strrep(groupName, '_p', '_u');
        elseif endsWith(groupName, '_u')
            pairedName = strrep(groupName, '_u', '_p');
        else
            pairedName = '';
        end
        
        if ~isempty(pairedName)
            pairedIdx = find(strcmp(elemGroupNames, pairedName));
            if ~isempty(pairedIdx)
                pairedElemsOnCores = zeros(nCores, 1);
                for c = 0:nCores-1
                    hasElems = h5read(meshFile, sprintf('/Partition/%d/Haselems', c));
                    if hasElems(pairedIdx)
                        elemRange = h5read(meshFile, sprintf('/Partition/%d/elemrange', c)) + 1;
                        nElems = elemRange(pairedIdx, 2) - elemRange(pairedIdx, 1) + 1;
                        pairedElemsOnCores(c+1) = nElems;
                    end
                end
                
                % Check if distributions match
                if ~isequal(elemsOnCores, pairedElemsOnCores)
                    fprintf('  *** ERROR: Element distribution does not match paired group %s ***\n', pairedName);
                    for c = 1:nCores
                        if elemsOnCores(c) ~= pairedElemsOnCores(c)
                            fprintf('    Core %d: %s has %d, %s has %d\n', ...
                                    c-1, groupName, elemsOnCores(c), pairedName, pairedElemsOnCores(c));
                        end
                    end
                else
                    fprintf('  ✓ Element distribution matches paired group %s\n', pairedName);
                end
            end
        end
    end
    
    fprintf('\n=== DIAGNOSTIC COMPLETE ===\n\n');
end
