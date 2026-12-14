function mesh = Partition_and_combine(mesh1, mesh2, nCPU)
    %#ok<*UNRCH>
    mesh.Lx = mesh1.Lx;
    mesh.Ly = mesh1.Ly;
    mesh.Lz = mesh1.Lz;


    coreData.NCores = nCPU;
    Nodes1Old = mesh1.Nodes;
    Nodes2Old = mesh2.Nodes;

    fprintf("Partitioning mesh for %d CPU cores...\n", nCPU);
    tic;

	NNodes = length(mesh1.Nodes);
    NPerElem = size(mesh1.elementgroups{1}.elements, 2)^2;
    NElems = size(mesh1.elementgroups{1}.elements, 1);

    ix = zeros(NPerElem*NElems,1);
    iy = zeros(NPerElem*NElems,1);
    for el=1:size(mesh1.elementgroups{1}.elements, 1)
        nds = mesh1.elementgroups{1}.elements(el,:);
        [allocX, allocY] = ndgrid(nds,nds);
        ix(NPerElem*(el-1)+1:NPerElem*el) = allocX(:);	
        iy(NPerElem*(el-1)+1:NPerElem*el) = allocY(:);	
    end
    Connections = sparse(ix, iy, 0*ix+1, NNodes, NNodes);

    %map = specdice(Connections,log2(nCPU));
    map = geodice(Connections, Nodes1Old, log2(nCPU));

    clear ix iy Connections
    Node1Locs = map'+1;


    F = scatteredInterpolant(Nodes1Old(:,1),Nodes1Old(:,2),Nodes1Old(:,3), Node1Locs, 'nearest', 'nearest');
    Node2Locs = F(mesh2.Nodes(:,1), mesh2.Nodes(:,2),mesh2.Nodes(:,3));


    fprintf("\tCalculated node locations in %.2f seconds\n", toc);
    tic;

    % Nodes
    nNodes1 = size(mesh1.Nodes,1);
    nNodes2 = size(mesh2.Nodes,1);

    AllNodes = [mesh1.Nodes; mesh2.Nodes];
    AllNodeLocs = [Node1Locs; Node2Locs];
    AllWeights = [mesh1.Weights; mesh2.Weights];

    [~,reorderNodes] = sort(AllNodeLocs);
    [~,OldToNew] = sort(reorderNodes);

    OldToNew_1 = OldToNew(1:nNodes1);
    OldToNew_2 = OldToNew(nNodes1+1:end);

    mesh.Nodes = AllNodes(reorderNodes,:);
    mesh.Weights = AllWeights(reorderNodes);
    coreData.NodeLocs = AllNodeLocs(reorderNodes);

    for c=1:nCPU
		NodeRange = find(coreData.NodeLocs==c);
		coreData.ToSave{c}.Noderange = uint64([min(NodeRange) max(NodeRange)]);
    end
    
    % Node Groups
    ngi = 0;
    for msh = 1:2
        if msh == 1
            mesh_temp = mesh1;
            OldToNew = OldToNew_1;
            NodeLocs = Node1Locs;
            Suffix = '_p';
        else
            mesh_temp = mesh2;
            OldToNew = OldToNew_2;
            NodeLocs = Node2Locs;
            Suffix = '_u';
        end
        for ng=1:length(mesh_temp.nodegroups)
            ngi = ngi+1;
            for el=1:length(mesh_temp.nodegroups{ng}.nodes)
                % Use the new node numbering after reordering
                coreData.NodeGroup{ngi}.core(el) = coreData.NodeLocs(OldToNew(mesh_temp.nodegroups{ng}.nodes(el)));
            end
            [~,reorderNodeGroup] = sort(coreData.NodeGroup{ngi}.core);
            coreData.NodeGroup{ngi}.core = coreData.NodeGroup{ngi}.core(reorderNodeGroup);
            NOLD = mesh_temp.nodegroups{ng}.nodes(reorderNodeGroup);
            mesh.nodegroups{ngi}.nodes = OldToNew(NOLD);
            mesh.nodegroups{ngi}.name = mesh_temp.nodegroups{ng}.name + Suffix;

            for c=1:nCPU
                myNodes = find(coreData.NodeGroup{ngi}.core==c);
                if isempty(myNodes)
                    coreData.ToSave{c}.hasnodegroup(ngi) = false;
                    coreData.ToSave{c}.NodeGrouprange(ngi,:) = [nan nan];
                else
                    coreData.ToSave{c}.hasnodegroup(ngi) = true;
                    coreData.ToSave{c}.NodeGrouprange(ngi,:) = uint64([min(myNodes) max(myNodes)]);
                end
            end
        end
    end

    fprintf("\tProcessed node groups in %.2f seconds\n", toc);

    % Element Groups
    for c=1:nCPU
        coreData.Nodes.Ghosts_ImReceiving{c} = [];
        coreData.Nodes.Ghosts_ImSending{c} = [];
    end

    n_eg1 = length(mesh1.elementgroups);
	for eg=1:length(mesh1.elementgroups)
        % Allocate for mesh1 (_p) - this determines the core assignment
		for el=1:size(mesh1.elementgroups{eg}.elements,1)
			eNodes = mesh1.elementgroups{eg}.elements(el,:);
			% Use original NodeLocs since elements still reference original indices
			cNodes = Node1Locs(eNodes);
			loc = min(cNodes);
			coreData.ElementGroup{eg}.core(el) = loc;
		end

        % Allocate mesh2 (_u) to the SAME cores as mesh1 (_p)
        % Since _p and _u represent the same geometric elements (just different orders),
        % they must be on the same core for each element
		for el=1:size(mesh2.elementgroups{eg}.elements,1)
            coreData.ElementGroup{eg+n_eg1}.core(el) = coreData.ElementGroup{eg}.core(el);
		end

        % Renumbering for mesh1 (_p)
		[~,reorderElems] = sort(coreData.ElementGroup{eg}.core);
		coreData.ElementGroup{eg}.core = coreData.ElementGroup{eg}.core(reorderElems);
        
        % Use the SAME reordering for mesh2 (_u) to keep elements paired
        coreData.ElementGroup{eg+n_eg1}.core = coreData.ElementGroup{eg+n_eg1}.core(reorderElems);

		EOLD = mesh1.elementgroups{eg}.elements;
		BEOLD = mesh1.elementgroups{eg}.bezier;

		ENEW = 0*EOLD;
		BE_NEW = 0*BEOLD;
        spans_new = 0*mesh1.elementgroups{eg}.element_spans;
		for n=1:size(EOLD,1)
			ENEW(n,:) = OldToNew_1(EOLD(reorderElems(n),:));
			BE_NEW(n,:,:) = BEOLD(reorderElems(n),:,:);
            spans_new(n,:) = mesh1.elementgroups{eg}.element_spans(reorderElems(n),:);
		end
		mesh.elementgroups{eg}.elements = ENEW;
		mesh.elementgroups{eg}.bezier = BE_NEW;
        mesh.elementgroups{eg}.name = mesh1.elementgroups{eg}.name + '_p';
        mesh.elementgroups{eg}.type = mesh1.elementgroups{eg}.type;
        mesh.elementgroups{eg}.element_spans = spans_new;

        EOLD = mesh2.elementgroups{eg}.elements;
		BEOLD = mesh2.elementgroups{eg}.bezier;

		ENEW = 0*EOLD;
		BE_NEW = 0*BEOLD;
        spans_new = 0*mesh2.elementgroups{eg}.element_spans;
		for n=1:size(EOLD,1)
			ENEW(n,:) = OldToNew_2(EOLD(reorderElems(n),:));
			BE_NEW(n,:,:) = BEOLD(reorderElems(n),:,:);
            spans_new(n,:) = mesh2.elementgroups{eg}.element_spans(reorderElems(n),:);
		end
		mesh.elementgroups{eg+n_eg1}.elements = ENEW;
		mesh.elementgroups{eg+n_eg1}.bezier = BE_NEW;
        mesh.elementgroups{eg+n_eg1}.name = mesh2.elementgroups{eg}.name + '_u';
        mesh.elementgroups{eg+n_eg1}.type = mesh2.elementgroups{eg}.type;
        mesh.elementgroups{eg+n_eg1}.element_spans = spans_new;

        % CoreData
        for c=1:nCPU
            myElems1 = find(coreData.ElementGroup{eg}.core==c);
            myElems2 = find(coreData.ElementGroup{eg+n_eg1}.core==c);
			if isempty(myElems1)
				coreData.ToSave{c}.haselems(eg) = false;
				coreData.ToSave{c}.Elemrange(eg,:) = [nan nan];
			else
				coreData.ToSave{c}.haselems(eg) = true;
				coreData.ToSave{c}.Elemrange(eg,:) = uint64([min(myElems1) max(myElems1)]);
			end
            if isempty(myElems2)
				coreData.ToSave{c}.haselems(eg+n_eg1) = false;
				coreData.ToSave{c}.Elemrange(eg+n_eg1,:) = [nan nan];
			else
				coreData.ToSave{c}.haselems(eg+n_eg1) = true;
				coreData.ToSave{c}.Elemrange(eg+n_eg1,:) = uint64([min(myElems2) max(myElems2)]);
            end
        end



        %Ghost Nodes
        for e=[eg, eg+n_eg1]
            for el=1:size(mesh.elementgroups{e}.elements,1)
                Nds = mesh.elementgroups{e}.elements(el,:);
                % Validate that all nodes are within bounds
                if max(Nds) > length(coreData.NodeLocs) || min(Nds) < 1
                    error('Element %d in group %d (%s) has invalid node indices: [%d, %d]', ...
                          el, e, mesh.elementgroups{e}.name, min(Nds), max(Nds));
                end
                
                % Nds now contains the new node numbering, get their core assignments
                NodeCores = coreData.NodeLocs(Nds);
                uniqCores = sort(unique(NodeCores));
                if (length(uniqCores)>1)
                    ElemOwner = coreData.ElementGroup{e}.core(el);
                    Ghosts = find(NodeCores~=ElemOwner);
                    GhostNodes = Nds(Ghosts); % These are in the new numbering system
                    GhostCores = NodeCores(Ghosts);
                    for j=1:length(Ghosts)
                        coreData.Nodes.Ghosts_ImReceiving{ElemOwner}(end+1) = GhostNodes(j);
                        coreData.Nodes.Ghosts_ImSending{GhostCores(j)}(end+1) = GhostNodes(j);
                    end
                end
            end
        end
	end

    %Remove duplicate ghosts
    for c=1:nCPU
		coreData.Nodes.Ghosts_ImReceiving{c} = sort(unique(coreData.Nodes.Ghosts_ImReceiving{c}));
		coreData.Nodes.Ghosts_ImSending{c} = sort(unique(coreData.Nodes.Ghosts_ImSending{c}));
        coreData.ToSave{c}.Ghosts = uint64(coreData.Nodes.Ghosts_ImReceiving{c});
    end

    fprintf("\tProcessed element groups in %.2f seconds\n", toc);

    % Validation checks
    fprintf("\nPerforming validation checks...\n");
    tic;
    
    % Check 1: Verify paired elements (_p and _u) are on the same core
    for eg=1:n_eg1
        if ~isequal(coreData.ElementGroup{eg}.core, coreData.ElementGroup{eg+n_eg1}.core)
            error('Core assignment mismatch: Elements in group %d (_p) and (_u) are not on the same cores', eg);
        end
    end
    fprintf("\t✓ Paired elements (_p and _u) are on the same cores\n");
    
    % Check 2: Verify element counts match between _p and _u groups
    for eg=1:n_eg1
        nElems_p = size(mesh.elementgroups{eg}.elements, 1);
        nElems_u = size(mesh.elementgroups{eg+n_eg1}.elements, 1);
        if nElems_p ~= nElems_u
            error('Element count mismatch: Group %d (_p) has %d elements, but (_u) has %d elements', ...
                  eg, nElems_p, nElems_u);
        end
    end
    fprintf("\t✓ Element counts match between _p and _u groups\n");
    
    % Check 3: Verify element spans match (same geometric elements)
    for eg=1:n_eg1
        if ~isequal(mesh.elementgroups{eg}.element_spans, mesh.elementgroups{eg+n_eg1}.element_spans)
            error('Element spans mismatch between group %d (_p) and (_u)', eg);
        end
    end
    fprintf("\t✓ Element spans match between _p and _u groups\n");
    
    % Check 4: Verify total number of nodes
    totalNodes = nNodes1 + nNodes2;
    if size(mesh.Nodes, 1) ~= totalNodes
        error('Node count mismatch: Expected %d, got %d', totalNodes, size(mesh.Nodes, 1));
    end
    fprintf("\t✓ Node count correct: %d nodes (%d _p + %d _u)\n", totalNodes, nNodes1, nNodes2);
    
    % Check 5: Verify all element nodes reference valid nodes
    for eg=1:length(mesh.elementgroups)
        maxNodeRef = max(mesh.elementgroups{eg}.elements(:));
        minNodeRef = min(mesh.elementgroups{eg}.elements(:));
        if maxNodeRef > totalNodes || minNodeRef < 1
            error('Element group %d (%s) has invalid node references [%d, %d]', ...
                  eg, mesh.elementgroups{eg}.name, minNodeRef, maxNodeRef);
        end
    end
    fprintf("\t✓ All element node references are valid\n");
    
    % Check 6: Verify ghost nodes are within valid range and properly assigned
    for c=1:nCPU
        if ~isempty(coreData.ToSave{c}.Ghosts)
            if max(coreData.ToSave{c}.Ghosts) > totalNodes || min(coreData.ToSave{c}.Ghosts) < 1
                error('Core %d has invalid ghost node references [%d, %d]', ...
                      c, min(coreData.ToSave{c}.Ghosts), max(coreData.ToSave{c}.Ghosts));
            end
            % Verify that ghost nodes are NOT owned by this core
            ghostNodeCores = coreData.NodeLocs(double(coreData.ToSave{c}.Ghosts));
            if any(ghostNodeCores == c)
                error('Core %d has ghost nodes that it actually owns', c);
            end
        end
    end
    fprintf("\t✓ All ghost node references are valid and properly assigned\n");
    
    % Check 7: Report ghost node statistics
    totalGhosts = 0;
    for c=1:nCPU
        nGhosts = length(coreData.ToSave{c}.Ghosts);
        totalGhosts = totalGhosts + nGhosts;
    end
    fprintf("\t✓ Total ghost node entries: %d (across all cores)\n", totalGhosts);
    
    % Check 8: Report element group statistics
    fprintf("\t✓ Element group statistics:\n");
    for eg=1:length(mesh.elementgroups)
        nElems = size(mesh.elementgroups{eg}.elements, 1);
        fprintf("\t  %s: %d elements\n", mesh.elementgroups{eg}.name, nElems);
    end
    
    fprintf("All validation checks passed in %.2f seconds\n", toc);

    mesh.coreData = coreData;
end