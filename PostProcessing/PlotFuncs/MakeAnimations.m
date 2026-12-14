function MakeAnimations(fldr, saveF, plots, Ly, Lz, defscale, videoRes, fRate)
	ctx = buildAnimationContext(fldr, saveF, Ly, Lz, defscale, videoRes, fRate);

	if isfield(plots, "Volumes") && plots.Volumes
		MakeVolumeAnimations(ctx);
	end

	if isfield(plots, "Faces") && plots.Faces
		MakeFaceAnimations(ctx);
	end

	if isfield(plots, "IPVolumes") && plots.IPVolumes
		MakeIPVolumeAnimations(ctx);
	end

	if isfield(plots, "IPSurfs") && plots.IPSurfs
		MakeIPSurfaceAnimations(ctx);
	end

	if isfield(plots, "Fancy") && plots.Fancy
		MakeFancyAnimations(ctx);
	end
end

function ctx = buildAnimationContext(fldr, saveF, Ly, Lz, defscale, videoRes, fRate)
	frameStride = 10;
	timeData = h5read(string(fldr) + "TimeData.hdf5", "/TimeData");
	frameIds = 0:frameStride:(size(timeData, 1) - 1);
	dataFiles = arrayfun(@(idx) string(fldr) + "results_" + string(idx) + ".hdf5", frameIds, 'UniformOutput', false);

	ctx = struct();
	ctx.Folder = string(fldr);
	ctx.SaveFolder = string(saveF);
	ctx.MeshFile = string(fldr) + "mesh_0.hdf5";
	ctx.FrameIds = frameIds;
	ctx.DataFiles = dataFiles;
	ctx.Ly = Ly;
	ctx.Lz = Lz;
	ctx.DefScale = defscale;
	ctx.VideoRes = videoRes;
	ctx.FrameRate = fRate;
end
