function MakeIPSurfaceAnimations(ctx)
	dataNames = ["qx", "qy"];
	componentAxes = ["x", "y"];
	YIP = h5read(ctx.MeshFile, "/Front_p/Yip");
	ZIP = h5read(ctx.MeshFile, "/Front_p/Zip");

	[figures, videos] = openOutputs(101:(numel(dataNames)+100), "Front_" + dataNames, ctx.SaveFolder, ctx.FrameRate);

	for frameIdx = 1:numel(ctx.DataFiles)
		dataFile = ctx.DataFiles{frameIdx};
		timeValue = h5read(dataFile, "/time");
		fprintf('IPSurfs: frame %d/%d (t=%.2f s)\n', frameIdx, numel(ctx.DataFiles), timeValue);

		for dataIdx = 1:numel(dataNames)
			set(0, 'CurrentFigure', figures(dataIdx));
			clf(figures(dataIdx));
			set(figures(dataIdx), 'Color', 'w');

			componentData = h5read(dataFile, "/Front_p/" + dataNames(dataIdx));
			plotIPSurf(YIP, ZIP, componentData, componentAxes(dataIdx), ctx.Ly);
			title(["t= " + string(timeValue) + " s"; dataNames(dataIdx)]);
			colormap(jet)
			colorbar
			writeFrame(videos{dataIdx}, figures(dataIdx), ctx.VideoRes);
		end
	end

	closeOutputs(figures, videos);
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

function plotIPSurf(X, Y, data, space, Ly)
	nPoints = 400;

	X = [X; 2 * Ly - X];
	Y = [Y; Y];
	if space == "x"
		data = [data; -data];
	else
		data = [data; data];
	end

	interpolant = scatteredInterpolant(X(:), Y(:), data(:), 'linear', 'none');
	[xGrid, yGrid] = meshgrid( ...
		linspace(min(X(:)), max(X(:)), nPoints), ...
		linspace(min(Y(:)), max(Y(:)), nPoints));
	valueGrid = interpolant(xGrid(:), yGrid(:));
	valueGrid = reshape(valueGrid, size(xGrid));

	surf(xGrid, yGrid, valueGrid, 'EdgeColor', 'interp', 'FaceColor', 'interp');
	xlabel('y')
	ylabel('z')
	view(2)
end
