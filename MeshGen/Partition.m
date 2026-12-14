function mesh = Partition(mesh, nCPU)
    %#ok<*UNRCH>

    coreData.NCores = nCPU;
    NodesOld = mesh.Nodes;

    fprintf("Partitioning mesh for %d CPU cores...\n", nCPU);
    tic;

	NNodes = length(mesh.Nodes);
	if true
		NPerElem = size(mesh.elementgroups{1}.elements, 2)^2;
        NElems = size(mesh.elementgroups{1}.elements, 1);

		ix = zeros(NPerElem*NElems,1);
		iy = zeros(NPerElem*NElems,1);
		for el=1:size(mesh.elementgroups{1}.elements, 1)
			nds = mesh.elementgroups{1}.elements(el,:);
			[allocX, allocY] = ndgrid(nds,nds);
			ix(NPerElem*(el-1)+1:NPerElem*el) = allocX(:);	
			iy(NPerElem*(el-1)+1:NPerElem*el) = allocY(:);	
		end
		Connections = sparse(ix, iy, 0*ix+1, NNodes, NNodes);
	
		%map = specdice(Connections,log2(nCPU));
        map = geodice(Connections, NodesOld, log2(nCPU));
	
		clear ix iy Connections
		NodeLocs = map'+1;
	else

		xClose = []; 
		yClose = [];
		zClose = [];
		for i=1:nCPU/4
			xClose = [xClose mesh.params.R mesh.params.R -mesh.params.R -mesh.params.R];
			yClose = [yClose -mesh.params.R mesh.params.R -mesh.params.R mesh.params.R];
			dz = (i-0.5)*mesh.params.H/14;
			zClose = [zClose dz dz dz dz];
		end
		n = 1:length(zClose);

		F = scatteredInterpolant(xClose',yClose', zClose', n', 'nearest', 'nearest');
		NodeLocs = F(mesh.Nodes(:,1), mesh.Nodes(:,2), mesh.Nodes(:,3));
		

	end

    fprintf("\tCalculated node locations in %.2f seconds\n", toc);
    tic;

    % Nodes
    [~,reorderNodes] = sort(NodeLocs);
    [~,OldToNew] = sort(reorderNodes);
    mesh.Nodes = NodesOld(reorderNodes,:);
    coreData.NodeLocs = NodeLocs(reorderNodes);

    for c=1:nCPU
		NodeRange = find(coreData.NodeLocs==c);
		coreData.ToSave{c}.Noderange = uint64([min(NodeRange) max(NodeRange)]);
    end
    

    % Node Groups
	for ng=1:length(mesh.nodegroups)
		for el=1:length(mesh.nodegroups{ng}.nodes)
			% Use the new node numbering after reordering
			coreData.NodeGroup{ng}.core(el) = coreData.NodeLocs(OldToNew(mesh.nodegroups{ng}.nodes(el)));
		end
        [~,reorderNodeGroup] = sort(coreData.NodeGroup{ng}.core);
		coreData.NodeGroup{ng}.core = coreData.NodeGroup{ng}.core(reorderNodeGroup);
		NOLD = mesh.nodegroups{ng}.nodes(reorderNodeGroup);
		mesh.nodegroups{ng}.nodes = OldToNew(NOLD);

        for c=1:nCPU
			myNodes = find(coreData.NodeGroup{ng}.core==c);
			if isempty(myNodes)
				coreData.ToSave{c}.hasnodegroup(ng) = false;
				coreData.ToSave{c}.NodeGrouprange(ng,:) = [nan nan];
			else
				coreData.ToSave{c}.hasnodegroup(ng) = true;
				coreData.ToSave{c}.NodeGrouprange(ng,:) = uint64([min(myNodes) max(myNodes)]);
			end
        end
	end

    fprintf("\tProcessed node groups in %.2f seconds\n", toc);

    % Element Groups
    for c=1:nCPU
        coreData.Nodes.Ghosts_ImReceiving{c} = [];
        coreData.Nodes.Ghosts_ImSending{c} = [];
    end

	for eg=1:length(mesh.elementgroups)
        % Allocate
		for el=1:size(mesh.elementgroups{eg}.elements,1)
			eNodes = mesh.elementgroups{eg}.elements(el,:);
			% Use original NodeLocs since elements still reference original indices
			cNodes = NodeLocs(eNodes);
			loc = min(cNodes);
			coreData.ElementGroup{eg}.core(el) = loc;
		end

        % Renumbering
		[~,reorderElems] = sort(coreData.ElementGroup{eg}.core);
		coreData.ElementGroup{eg}.core = coreData.ElementGroup{eg}.core(reorderElems);
		EOLD = mesh.elementgroups{eg}.elements;
		BEOLD = mesh.elementgroups{eg}.bezier;

		ENEW = 0*EOLD;
		BE_NEW = 0*BEOLD;
		for n=1:size(EOLD,1)
			ENEW(n,:) = OldToNew(EOLD(reorderElems(n),:));
			BE_NEW(n,:,:) = BEOLD(reorderElems(n),:,:);
		end
		mesh.elementgroups{eg}.elements = ENEW;
		mesh.elementgroups{eg}.bezier = BE_NEW;

        % CoreData
        for c=1:nCPU
            myElems = find(coreData.ElementGroup{eg}.core==c);
			if isempty(myElems)
				coreData.ToSave{c}.haselems(eg) = false;
				coreData.ToSave{c}.Elemrange(eg,:) = [nan nan];
			else
				coreData.ToSave{c}.haselems(eg) = true;
				coreData.ToSave{c}.Elemrange(eg,:) = uint64([min(myElems) max(myElems)]);
			end
        end

        %Ghost Nodes
        for el=1:size(mesh.elementgroups{eg}.elements,1)
			Nds = mesh.elementgroups{eg}.elements(el,:);
			% Nds now contains the new node numbering, get their core assignments
			NodeCores = coreData.NodeLocs(Nds);
			uniqCores = sort(unique(NodeCores));
			if (length(uniqCores)>1)
				ElemOwner = coreData.ElementGroup{eg}.core(el);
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

    %Remove duplicate ghosts
    for c=1:nCPU
		coreData.Nodes.Ghosts_ImReceiving{c} = sort(unique(coreData.Nodes.Ghosts_ImReceiving{c}));
		coreData.Nodes.Ghosts_ImSending{c} = sort(unique(coreData.Nodes.Ghosts_ImSending{c}));
        coreData.ToSave{c}.Ghosts = uint64(coreData.Nodes.Ghosts_ImReceiving{c});
    end

    fprintf("\tProcessed element groups in %.2f seconds\n", toc);

    mesh.coreData = coreData;
end