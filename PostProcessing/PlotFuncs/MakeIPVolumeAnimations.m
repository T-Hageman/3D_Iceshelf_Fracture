function MakeIPVolumeAnimations(ctx)
	dataNames = ["exx", "eyy", "ezz", "exy", "exz", "eyz", "sxx", "syy", "szz", "sxy", "sxz", "syz"];

	XIP = h5read(ctx.MeshFile, "/Interior_u/Xip");
	YIP = h5read(ctx.MeshFile, "/Interior_u/Yip");
	ZIP = h5read(ctx.MeshFile, "/Interior_u/Zip");

	for plane = ["xz", "yz"]
		outputNames = plane + "_" + dataNames;
		[figures, videos] = openOutputs(1:numel(dataNames), outputNames, ctx.SaveFolder, ctx.FrameRate);

		for frameIdx = 1:numel(ctx.DataFiles)
			dataFile = ctx.DataFiles{frameIdx};
			timeValue = h5read(dataFile, "/time");
			fprintf('IPVolumes (%s): frame %d/%d (t=%.2f s)\n', plane, frameIdx, numel(ctx.DataFiles), timeValue);

			for dataIdx = 1:numel(dataNames)
				set(0, 'CurrentFigure', figures(dataIdx));
				clf(figures(dataIdx));
				set(figures(dataIdx), 'Color', 'w');

				componentData = h5read(dataFile, "/Interior_u/" + dataNames(dataIdx));
				plotIPData(XIP, YIP, ZIP, componentData, plane, ctx.Ly, dataNames(dataIdx));
				title(["t= " + string(timeValue) + " s"; dataNames(dataIdx)]);
				colormap(jet)
				colorbar
				writeFrame(videos{dataIdx}, figures(dataIdx), ctx.VideoRes);
			end
		end

		closeOutputs(figures, videos);
	end
end

function [figures, videos] = openOutputs(figureIds, outputNames, saveFolder, frameRate)
	nOutputs = numel(outputNames);
	figures = gobjects(1, nOutputs);
	videos = cell(1, nOutputs);

	for i = 1:nOutputs
		figures(i) = figure(figureIds(i));
		figures(i).Visible = 'off';
		figures(i).Units = 'inches';
		figures(i).Position = [0 0 19.2 10.8];
		figures(i).Color = 'w';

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

function plotIPData(Xip, Yip, Zip, data, face, Ly, componentName)
	persistent cache

	componentName = string(componentName);
	face = string(face);
	componentSpace = extractAfter(componentName, strlength(componentName) - 2);
	componentField = extractBefore(componentName, 2);
	cacheKey = matlab.lang.makeValidName(sprintf('%s_%d_%0.12g', face, numel(Xip), Ly));

	if isempty(cache) || ~isfield(cache, cacheKey)
		cache.(cacheKey) = buildCacheEntry(Xip, Yip, Zip, face, Ly);
	end

	entry = cache.(cacheKey);
	entry.Interpolant.Values = mirrorFieldData(data, componentSpace);

	valueGrid = entry.Interpolant(entry.XGrid(:), entry.YGrid(:), entry.ZGrid(:));
	valueGrid = reshape(valueGrid, size(entry.XGrid));

	if face == "xz"
		surf( ...
			squeeze(entry.XGrid)', ...
			squeeze(entry.ZGrid)', ...
			squeeze(valueGrid)', ...
			'EdgeColor', 'interp', 'FaceColor', 'interp');
		xlabel('x')
		ylabel('z')
	else
		surf( ...
			squeeze(entry.YGrid), ...
			squeeze(entry.ZGrid), ...
			squeeze(valueGrid), ...
			'EdgeColor', 'interp', 'FaceColor', 'interp');
		xlabel('y')
		ylabel('z')
	end

	if componentField == "e"
		clim([-0.2, 0.2])
	end
	if componentField == "s"
		clim([-1, 1] * 9.81 * 1000 * 0.25)
	end
	view(2)

	cache.(cacheKey) = entry;
end

function entry = buildCacheEntry(Xip, Yip, Zip, face, Ly)
	nPoints = 400;

	xv = Xip(:);
	yv = Yip(:);
	zv = Zip(:);

	xv = [xv; xv; -xv; -xv];
	yv = [yv; 2 * Ly - yv; yv; 2 * Ly - yv];
	zv = [zv; zv; zv; zv];

	if face == "xz"
		[xGrid, yGrid, zGrid] = meshgrid( ...
			linspace(min(xv), max(xv), nPoints), ...
			Ly, ...
			linspace(min(zv), max(zv), nPoints));
	else
		[xGrid, yGrid, zGrid] = meshgrid( ...
			0, ...
			linspace(min(yv), max(yv), nPoints), ...
			linspace(min(zv), max(zv), nPoints));
	end

	entry = struct( ...
		'XGrid', xGrid, ...
		'YGrid', yGrid, ...
		'ZGrid', zGrid, ...
		'Interpolant', scatteredInterpolant(xv, yv, zv, zeros(size(xv)), 'linear', 'none'));
end

function mirroredData = mirrorFieldData(data, componentSpace)
	dataVec = data(:);

	if componentSpace == "xx" || componentSpace == "yy" || componentSpace == "zz" || componentSpace == "xz"
		dataVec = [dataVec; dataVec];
	else
		dataVec = [dataVec; -dataVec];
	end

	if componentSpace == "xx" || componentSpace == "yy" || componentSpace == "zz" || componentSpace == "yz"
		mirroredData = [dataVec; dataVec];
	else
		mirroredData = [dataVec; -dataVec];
	end
end
