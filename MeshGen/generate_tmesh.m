function generate_tmesh(thicknesses, outputDir, showMesh, meshpartRoot, igafemRoot)
%GENERATE_TMESH Write the partitioned unequal-order meshes for the paper.
%   Optional Meshpart and IGA-FEM roots override dependencies/meshpart and
%   dependencies/igafem in the repository.
    sourceDir = fileparts(mfilename('fullpath'));
    repoDir = fileparts(sourceDir);
    if nargin < 1
        thicknesses = [100, 200];
    end
    if nargin < 2
        outputDir = fullfile(repoDir, 'Meshes');
    end
    if nargin < 3
        showMesh = false;
    end
    if nargin < 4 || isempty(meshpartRoot)
        meshpartRoot = fullfile(repoDir, 'dependencies', 'meshpart');
    end
    if nargin < 5 || isempty(igafemRoot)
        igafemRoot = fullfile(repoDir, 'dependencies', 'igafem');
    end
    validateattributes(thicknesses, {'numeric'}, {'vector','nonempty','positive','integer','finite'});
    assert(all(ismember(thicknesses, [100, 200, 300, 400, 500])), ...
        'Thicknesses must be among 100, 200, 300, 400 and 500 m, the values the generator was used for.');

    meshpartSources = fullfile(meshpartRoot, 'src');
    nurbsSources = fullfile(igafemRoot, 'nurbs-geopdes', 'inst');
    bezierSources = fullfile(igafemRoot, 'nurbs-util');
    CheckDependency('Meshpart v1.1', meshpartSources, ["geodice", "dice", "geopart"]);
    CheckDependency('IGA-FEM v2 NURBS', nurbsSources, ...
        ["nrbmak", "nrbdegelev", "nrbkntins", "bspdegelev", "bspkntins", "findspan"]);
    CheckDependency('IGA-FEM v2 Bézier extraction', bezierSources, "bezierExtraction");

    addpath(genpath(meshpartSources));
    addpath(bezierSources);
    addpath(nurbsSources);

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    if showMesh
        addpath(fullfile(repoDir, 'PostProcessing', 'PlotFuncs'));
    end

    if isempty(gcp('nocreate'))
        parpool('threads', 8);
    end

    nCPU = 32;
    LX = 2500;
    LY = 500;
    dx = 25;
    nRef = 4;
    nPerLayer = 3;
    p_low = 1;
    p_high = 2;
    C0Repeats = 1;
    dxSizes = dx ./ (2 .^ (0:nRef));

    originalRng = rng;
    restoreRng = onCleanup(@() rng(originalRng)); %#ok<NASGU>
    for LZ = thicknesses(:).'
        % Geometric partitioning uses random trials. Start each mesh from a fixed seed.
        rng(0, 'twister');
        fileName = sprintf('2.5k_%dm_Mesh_dxMax%gm_dxMin%g_c%d.h5', ...
            LZ, max(dxSizes), min(dxSizes), nCPU);
        fprintf("Generating low-order mesh (p=%d) with element sizes: ", p_low)
        disp(dxSizes)
        tic
        mesh_p = create_anchors_3D(p_low, C0Repeats, LX, LY, LZ, dx, nRef, nPerLayer);
        t = toc;
        fprintf("\tLow-order nodes generated in %.2f seconds\n", t);
        fprintf("\tNumber of Nodes: %d\n", length(mesh_p.Nodes));

        fprintf("Generating high-order mesh (p=%d) with element sizes: ", p_high)
        disp(dxSizes)
        tic
        mesh_u = create_anchors_3D(p_high, C0Repeats, LX, LY, LZ, dx, nRef, nPerLayer);
        t = toc;
        fprintf("\tHigh-order nodes generated in %.2f seconds\n", t);
        fprintf("\tNumber of Nodes: %d\n", length(mesh_u.Nodes));

        % Process both meshes
        mesh_p = process_anchors_3D(mesh_p);
        mesh_u = process_anchors_3D(mesh_u);

        % Partition the low-order mesh first (this defines the domain decomposition)
        fprintf("Partitioning and combining mesh...\n");
        mesh_combined = Partition_and_combine(mesh_p, mesh_u, nCPU);


        WriteMesh(fullfile(outputDir, fileName), mesh_combined);
        if showMesh
            PlotMesh(mesh_combined);
        end
    end
end

function CheckDependency(packageName, sourceDir, functions)
    files = functions + ".m";
    missing = files(~isfile(fullfile(sourceDir, files)));
    if ~isempty(missing)
        error('IceShelf:MissingMeshDependency', ...
            'Missing %s files in %s (%s). See the mesh setup in README.md.', ...
            packageName, sourceDir, strjoin(missing, ', '));
    end
end

function WriteMesh(destination, mesh)
    tempBase = string(tempname(fileparts(destination)));
    tempFile = tempBase + ".h5";
    cleanup = onCleanup(@() RemoveTempFile(tempFile)); %#ok<NASGU>
    SaveToHDF(tempBase, mesh);
    [ok, message] = movefile(tempFile, destination, 'f');
    assert(ok, '%s', message);
end

function RemoveTempFile(fileName)
    if isfile(fileName)
        delete(fileName);
    end
end

function PlotMesh(mesh)
    figure();
    tlo = tiledlayout(2,3,"TileSpacing","compact");

    % Top row: p mesh element groups
    ax1 = nexttile(tlo,1);
    hold(ax1,'on'); view(ax1,3); axis(ax1,'equal'); grid(ax1,'on');
    colors_p = lines(length(mesh.elementgroups));
    for eg = 1:length(mesh.elementgroups)
        if endsWith(mesh.elementgroups{eg}.name,'_p') && ~contains(mesh.elementgroups{eg}.name,'Exterior')
            groupName = mesh.elementgroups{eg}.name;
            elements = mesh.elementgroups{eg}.elements;
            clear srf_x srf_y srf_z
            for el = 1:size(elements,1)
                if isfield(mesh.elementgroups{eg},'element_spans')
                    Span = mesh.elementgroups{eg}.element_spans(el,:);
                    if (Span(1)==Span(2)) %x-plane
                        srf_x(el,:) = [Span(1) Span(1) Span(1) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(4) Span(4) Span(3)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(6) Span(6)]*mesh.Lz;
                    elseif (Span(3)==Span(4)) %y-plane
                        srf_x(el,:) = [Span(1) Span(2) Span(2) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(3) Span(3) Span(3)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(6) Span(6)]*mesh.Lz;
                    else %z-plane
                        srf_x(el,:) = [Span(1) Span(2) Span(2) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(3) Span(4) Span(4)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(5) Span(5)]*mesh.Lz;
                    end
                end
            end
            if exist('srf_x','var')
                patch(ax1,srf_x', srf_y', srf_z', srf_z', 'FaceColor', colors_p(eg,:), 'EdgeColor', 'k','FaceAlpha',1.0);
            end
            if ~isempty(elements)
                firstElementNodes = mesh.Nodes(elements(:), :);
                meanPos = mean(firstElementNodes, 1);
                text(ax1,meanPos(1), meanPos(2), meanPos(3), groupName, 'FontSize', 10, 'Color', colors_p(eg,:), 'FontWeight', 'bold');
            end
        end
    end
    title(ax1,'p mesh Element Groups');

    % Top row: p mesh node groups
    ax2 = nexttile(tlo,2);
    hold(ax2,'on'); view(ax2,3); axis(ax2,'equal'); grid(ax2,'on');
    colors_ng = lines(length(mesh.nodegroups));
    for ng = 1:length(mesh.nodegroups)
        if endsWith(mesh.nodegroups{ng}.name,'_p')
            nodes = mesh.nodegroups{ng}.nodes;
            plot3(ax2,mesh.Nodes(nodes,1), mesh.Nodes(nodes,2), mesh.Nodes(nodes,3), '.', 'Color', colors_ng(ng,:));
            meanPos = mean(mesh.Nodes(nodes,:),1);
            text(ax2,meanPos(1), meanPos(2), meanPos(3), mesh.nodegroups{ng}.name, 'FontSize', 12, 'Color', colors_ng(ng,:));
        end
    end
    title(ax2,'p mesh Node Groups');

    % Bottom row: u mesh element groups
    ax4 = nexttile(tlo,4);
    hold(ax4,'on'); view(ax4,3); axis(ax4,'equal'); grid(ax4,'on');
    colors_u = lines(length(mesh.elementgroups));
    for eg = 1:length(mesh.elementgroups)
        if endsWith(mesh.elementgroups{eg}.name,'_u') && ~contains(mesh.elementgroups{eg}.name,'Exterior')
            groupName = mesh.elementgroups{eg}.name;
            elements = mesh.elementgroups{eg}.elements;
            clear srf_x srf_y srf_z
            for el = 1:size(elements,1)
                if isfield(mesh.elementgroups{eg},'element_spans')
                    Span = mesh.elementgroups{eg}.element_spans(el,:);
                    if (Span(1)==Span(2)) %x-plane
                        srf_x(el,:) = [Span(1) Span(1) Span(1) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(4) Span(4) Span(3)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(6) Span(6)]*mesh.Lz;
                    elseif (Span(3)==Span(4)) %y-plane
                        srf_x(el,:) = [Span(1) Span(2) Span(2) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(3) Span(3) Span(3)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(6) Span(6)]*mesh.Lz;
                    else %z-plane
                        srf_x(el,:) = [Span(1) Span(2) Span(2) Span(1)]*mesh.Lx;
                        srf_y(el,:) = [Span(3) Span(3) Span(4) Span(4)]*mesh.Ly;
                        srf_z(el,:) = [Span(5) Span(5) Span(5) Span(5)]*mesh.Lz;
                    end
                end
            end
            if exist('srf_x','var')
                patch(ax4,srf_x', srf_y', srf_z', srf_z', 'FaceColor', colors_u(eg,:), 'EdgeColor', 'k','FaceAlpha',1.0);
            end
            if ~isempty(elements)
                firstElementNodes = mesh.Nodes(elements(:), :);
                meanPos = mean(firstElementNodes, 1);
                text(ax4,meanPos(1), meanPos(2), meanPos(3), groupName, 'FontSize', 10, 'Color', colors_u(eg,:), 'FontWeight', 'bold');
            end
        end
    end
    title(ax4,'u mesh Element Groups');

    % Bottom row: u mesh node groups
    ax5 = nexttile(tlo,5);
    hold(ax5,'on'); view(ax5,3); axis(ax5,'equal'); grid(ax5,'on');
    colors_ng = lines(length(mesh.nodegroups));
    for ng = 1:length(mesh.nodegroups)
        if endsWith(mesh.nodegroups{ng}.name,'_u')
            nodes = mesh.nodegroups{ng}.nodes;
            plot3(ax5,mesh.Nodes(nodes,1), mesh.Nodes(nodes,2), mesh.Nodes(nodes,3), '.', 'Color', colors_ng(ng,:));
            meanPos = mean(mesh.Nodes(nodes,:),1);
            text(ax5,meanPos(1), meanPos(2), meanPos(3), mesh.nodegroups{ng}.name, 'FontSize', 12, 'Color', colors_ng(ng,:));
        end
    end
    title(ax5,'u mesh Node Groups');

	% Node and Cores
	clr = distinguishable_colors(mesh.coreData.NCores);

	ax6 = nexttile(tlo,6);
	for c=1:mesh.coreData.NCores
		N = mesh.Nodes(mesh.coreData.NodeLocs==c,:);
		plot3(ax6, N(:,1), N(:,2), N(:,3), '*','Color',clr(c,:));
		hold on
	end

	axis equal
	view(3);
end
