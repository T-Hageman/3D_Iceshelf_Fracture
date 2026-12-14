function MakeFaceAnimations(ctx)
	dataNames = ["ux", "uy", "uz", "p", "hCrack", "broken", "Sw"];
	groupNames = "/" + ["Front_u", "Front_u", "Front_u", "Front_p", "Front_u", "Front_u", "Front_p"] + "/";
	outputNames = ["p", "hCrack", "broken", "Sw", "OverPressure"];

	XMesh = h5read(ctx.MeshFile, groupNames(1) + "X");
	YMesh = h5read(ctx.MeshFile, groupNames(1) + "Y");
	ZMesh = h5read(ctx.MeshFile, groupNames(1) + "Z");

	[figures, videos] = openOutputs(104:108, outputNames, ctx.SaveFolder, ctx.FrameRate);
	zRef = [];
	crack = [];

	for frameIdx = 1:numel(ctx.DataFiles)
		dataFile = ctx.DataFiles{frameIdx};
		timeValue = h5read(dataFile, "/time");
		fprintf('Faces: frame %d/%d (t=%.2f s)\n', frameIdx, numel(ctx.DataFiles), timeValue);

		frameData = cell(1, numel(dataNames));
		for dataIdx = 1:numel(dataNames)
			frameData{dataIdx} = h5read(dataFile, groupNames(dataIdx) + dataNames(dataIdx));
		end

		if isempty(zRef) || timeValue <= 0.0
			zRef = frameData{3};
		end

		if isempty(crack)
			crackOld = frameData{6};
			crack = frameData{6};
		else
			crackOld = crack;
			crack = frameData{6};
		end

		for outputIdx = 1:numel(outputNames)
			set(0, 'CurrentFigure', figures(outputIdx));
			clf(figures(outputIdx));
			set(figures(outputIdx), 'Color', 'w');

			RenderFaceFrame(outputIdx, XMesh, YMesh, ZMesh, frameData, crackOld, zRef, timeValue, ctx);
			colorbar

			axis image
			view(90, 0)
			colormap(jet)
			writeFrame(videos{outputIdx}, figures(outputIdx), ctx.VideoRes);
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
