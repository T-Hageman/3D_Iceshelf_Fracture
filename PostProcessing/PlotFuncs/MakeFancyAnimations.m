function MakeFancyAnimations(ctx)
	XExt = h5read(ctx.MeshFile, "/Exterior_u/X");
	YExt = h5read(ctx.MeshFile, "/Exterior_u/Y");
	ZExt = h5read(ctx.MeshFile, "/Exterior_u/Z");

	XFrnt = h5read(ctx.MeshFile, "/Front_u/X");
	YFrnt = h5read(ctx.MeshFile, "/Front_u/Y");
	ZFrnt = h5read(ctx.MeshFile, "/Front_u/Z");

	iceColor = [0.82 0.90 0.97];
	waterColor = [0.04 0.16 0.54];
	backgroundColor = [0.10 0.12 0.16];
	[figures, videos] = openOutputs(31, "Fancy_3D", ctx.SaveFolder, ctx.FrameRate, backgroundColor, 'opengl');

	zRefExt = [];
	zRefFront = [];

	for frameIdx = 1:numel(ctx.DataFiles)
		dataFile = ctx.DataFiles{frameIdx};
		timeValue = h5read(dataFile, "/time");
		fprintf('Fancy: frame %d/%d (t=%.2f s)\n', frameIdx, numel(ctx.DataFiles), timeValue);

		uxExt = h5read(dataFile, "/Exterior_u/ux");
		uyExt = h5read(dataFile, "/Exterior_u/uy");
		uzExt = h5read(dataFile, "/Exterior_u/uz");

		uxFront = h5read(dataFile, "/Front_u/ux");
		uyFront = h5read(dataFile, "/Front_u/uy");
		uzFront = h5read(dataFile, "/Front_u/uz");
		hCrack = h5read(dataFile, "/Front_u/hCrack");
		broken = h5read(dataFile, "/Front_u/broken");
		Sw = h5read(dataFile, "/Front_p/Sw");

		if isempty(zRefExt) || timeValue <= 1.0
			zRefExt = uzExt;
			zRefFront = uzFront;
		end

		duzExt = uzExt - zRefExt;
		duzFront = uzFront - zRefFront;
		wetElems = (mean(broken, 1) > 0.5) & (mean(Sw, 1) > 0.5);

		set(0, 'CurrentFigure', figures(1));
		clf(figures(1));
		set(figures(1), 'Color', backgroundColor);
		hold on

		[mX, mY, mZ, mdx, mdy, mdz] = mirrorAndFilterFaces(XExt, YExt, ZExt, uxExt, uyExt, duzExt);
		plotNodeDataFlat(mX, mY, mZ, mdx, mdy, mdz, ctx.DefScale, iceColor, 0.75);

		if any(wetElems)
			wX = XFrnt(:, wetElems);
			wY = YFrnt(:, wetElems);
			wZ = ZFrnt(:, wetElems);
			wux = uxFront(:, wetElems);
			wuy = uyFront(:, wetElems);
			wuz = duzFront(:, wetElems);
			wh = hCrack(:, wetElems);

			[mX, mY, mZ, mdx, mdy, mdz] = mirrorAndFilterFaces(wX + wh / 2, wY, wZ, wux, wuy, wuz);
			plotNodeDataFlat(mX, mY, mZ, mdx, mdy, mdz, ctx.DefScale, waterColor, 1.0);

			[mX, mY, mZ, mdx, mdy, mdz] = mirrorAndFilterFaces(-(wX + wh / 2), wY, wZ, -wux, wuy, wuz);
			plotNodeDataFlat(mX, mY, mZ, mdx, mdy, mdz, ctx.DefScale, waterColor, 1.0);

			[capX, capY, capZ, capdx, capdy, capdz] = buildWaterCap(XFrnt, YFrnt, ZFrnt, uxFront, uyFront, duzFront, hCrack, wetElems);
			if ~isempty(capX)
				[mX, mY, mZ, mdx, mdy, mdz] = mirrorAndFilterFaces(capX, capY, capZ, capdx, capdy, capdz);
				plotNodeDataFlat(mX, mY, mZ, mdx, mdy, mdz, ctx.DefScale, waterColor, 1.0);
			end
		end

		view(-30, 20)
		camlight('headlight')
		camlight(45, 30)
		lighting gouraud
		axis image
		axis off
		xlim([-2500, 2500]*1.1)
		ylim([-500, 500]*1.1)
		zlim([-200, 700])

		text(0.02, 0.96, sprintf('t = %.1f s', timeValue), ...
			'Units', 'normalized', 'FontSize', 18, ...
			'Color', [0.92 0.92 0.92], 'FontWeight', 'bold');

		hold off
		writeFrame(videos{1}, figures(1), ctx.VideoRes);
	end

	closeOutputs(figures, videos);
end

function [figures, videos] = openOutputs(figureIds, outputNames, saveFolder, frameRate, backgroundColor, rendererName)
	nOutputs = numel(outputNames);
	figures = gobjects(1, nOutputs);
	videos = cell(1, nOutputs);

	for i = 1:nOutputs
		figures(i) = figure(figureIds(i));
		figures(i).Visible = 'off';
		figures(i).Units = 'inches';
		figures(i).Position = [0 0 19.2 10.8];
		figures(i).Color = backgroundColor;
		figures(i).Renderer = rendererName;

		videos{i} = VideoWriter(string(saveFolder) + "/" + string(outputNames(i)) + ".mp4", 'MPEG-4');
		videos{i}.FrameRate = frameRate;
		open(videos{i});
	end
end

function closeOutputs(figures, videos)
	for i = 1:numel(videos)
		close(videos{i});
		if isgraphics(figures(i))
			close(figures(i));
		end
	end
end

function writeFrame(vidWriter, fig, dpi)
	img = print(fig, '-RGBImage', ['-r', num2str(dpi)]);
	writeVideo(vidWriter, img);
end

function plotNodeDataFlat(X, Y, Z, dx, dy, dz, defScale, faceColor, faceAlpha)
	order = [1 2 4 3];
	Xel = X(order, :) + defScale * dx(order, :);
	Yel = Y(order, :) + defScale * dy(order, :);
	Zel = Z(order, :) + defScale * dz(order, :);

	patch('XData', Xel, 'YData', Yel, 'ZData', Zel, ...
		'FaceColor', faceColor, 'EdgeColor', 'none', ...
		'FaceAlpha', faceAlpha, 'FaceLighting', 'gouraud', ...
		'SpecularStrength', 0.3, 'AmbientStrength', 0.5, ...
		'DiffuseStrength', 0.8);
end

function [Xo, Yo, Zo, dxo, dyo, dzo] = mirrorAndFilterFaces(X, Y, Z, dx, dy, dz)
	tolerance = 1e-10 * max(abs([X(:); Y(:)]));
	onX0 = all(abs(X) < tolerance, 1);
	onY0 = all(abs(Y) < tolerance, 1);
	keepFaces = ~onX0 & ~onY0;

	Xo = [X(:, keepFaces), -X(:, keepFaces), X(:, keepFaces), -X(:, keepFaces)];
	Yo = [Y(:, keepFaces), Y(:, keepFaces), -Y(:, keepFaces), -Y(:, keepFaces)];
	Zo = [Z(:, keepFaces), Z(:, keepFaces), Z(:, keepFaces), Z(:, keepFaces)];
	dxo = [dx(:, keepFaces), -dx(:, keepFaces), dx(:, keepFaces), -dx(:, keepFaces)];
	dyo = [dy(:, keepFaces), dy(:, keepFaces), -dy(:, keepFaces), -dy(:, keepFaces)];
	dzo = [dz(:, keepFaces), dz(:, keepFaces), dz(:, keepFaces), dz(:, keepFaces)];
end

function [capX, capY, capZ, capdx, capdy, capdz] = buildWaterCap(X, Y, Z, dx, dy, dz, h, wetElems)
	nNodes = size(X, 1);
	nElems = size(X, 2);
	wet = false(1, nElems);
	wet(wetElems) = true;

	tolerance = 1e-8 * max(abs([Y(:); Z(:)]));
	if tolerance == 0
		tolerance = 1e-8;
	end
	Yrounded = round(Y / tolerance) * tolerance;
	Zrounded = round(Z / tolerance) * tolerance;

	[~, ~, nodeID] = unique([Yrounded(:), Zrounded(:)], 'rows');
	nodeID = reshape(nodeID, nNodes, nElems);

	edgeStart = [1 2 3 4];
	edgeEnd = [2 3 4 1];
	wetIdx = find(wet);
	edgeMap = containers.Map('KeyType', 'char', 'ValueType', 'any');

	for idx = 1:numel(wetIdx)
		elem = wetIdx(idx);
		for edge = 1:nNodes
			n1 = nodeID(edgeStart(edge), elem);
			n2 = nodeID(edgeEnd(edge), elem);
			key = sprintf('%d-%d', min(n1, n2), max(n1, n2));
			if edgeMap.isKey(key)
				edgeMap(key) = [edgeMap(key); elem, edgeStart(edge), edgeEnd(edge)];
			else
				edgeMap(key) = [elem, edgeStart(edge), edgeEnd(edge)];
			end
		end
	end

	keys = edgeMap.keys;
	boundaryEdges = zeros(0, 3);
	for idx = 1:numel(keys)
		edgeInfo = edgeMap(keys{idx});
		if size(edgeInfo, 1) == 1
			boundaryEdges(end + 1, :) = edgeInfo; %#ok<AGROW>
		end
	end

	if isempty(boundaryEdges)
		capX = [];
		capY = [];
		capZ = [];
		capdx = [];
		capdy = [];
		capdz = [];
		return
	end

	nBoundary = size(boundaryEdges, 1);
	capX = zeros(4, nBoundary);
	capY = zeros(4, nBoundary);
	capZ = zeros(4, nBoundary);
	capdx = zeros(4, nBoundary);
	capdy = zeros(4, nBoundary);
	capdz = zeros(4, nBoundary);

	for idx = 1:nBoundary
		elem = boundaryEdges(idx, 1);
		node1 = boundaryEdges(idx, 2);
		node2 = boundaryEdges(idx, 3);

		x1 = X(node1, elem);
		y1 = Y(node1, elem);
		z1 = Z(node1, elem);
		x2 = X(node2, elem);
		y2 = Y(node2, elem);
		z2 = Z(node2, elem);

		ux1 = dx(node1, elem);
		uy1 = dy(node1, elem);
		uz1 = dz(node1, elem);
		ux2 = dx(node2, elem);
		uy2 = dy(node2, elem);
		uz2 = dz(node2, elem);

		h1 = h(node1, elem);
		h2 = h(node2, elem);

		capX(:, idx) = [x1 + h1 / 2; x2 + h2 / 2; -(x2 + h2 / 2); -(x1 + h1 / 2)];
		capY(:, idx) = [y1; y2; y2; y1];
		capZ(:, idx) = [z1; z2; z2; z1];
		capdx(:, idx) = [ux1; ux2; -ux2; -ux1];
		capdy(:, idx) = [uy1; uy2; uy2; uy1];
		capdz(:, idx) = [uz1; uz2; uz2; uz1];
	end
end
