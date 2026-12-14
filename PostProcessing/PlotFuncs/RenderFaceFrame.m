function RenderFaceFrame(outputIdx, XMesh, YMesh, ZMesh, frameData, crackOld, zRef, timeValue, ctx)
	if outputIdx == 1
		pData = frameData{4};
		pData(crackOld ~= 1.0) = nan;
		PlotMirroredFaceData(XMesh, YMesh, ZMesh, pData, frameData, zRef, 0.0);
		title(["t= " + string(timeValue) + " s"; "p [Pa]"]);
	elseif outputIdx == 2
		hData = frameData{5};
		hData(crackOld ~= 1.0) = nan;
		PlotMirroredFaceData(XMesh, YMesh, ZMesh, hData, frameData, zRef, 0.0);
		title(["t= " + string(timeValue) + " s"; "h [mm]"]);
		colorLimits = clim();
		clim([0, max(1e-6, colorLimits(2))]);
	elseif outputIdx == 3
		PlotMirroredFaceData(XMesh, YMesh, ZMesh, frameData{6}, frameData, zRef, 0.0);
		title(["t= " + string(timeValue) + " s"; "crack surface"]);
	elseif outputIdx == 4
		swData = frameData{7};
		swData(crackOld ~= 1.0) = nan;
		PlotMirroredFaceData(XMesh, YMesh, ZMesh, swData, frameData, zRef, 0.0);
		title(["t= " + string(timeValue) + " s"; "Water saturation"]);
	else
		pOver = frameData{4} - (ctx.Lz - ZMesh) * 9.81 * 1000.0;
		pOver(crackOld ~= 1.0) = nan;
		PlotMirroredFaceData(XMesh, YMesh, ZMesh, pOver, frameData, zRef, 0.0);
		title(["t= " + string(timeValue) + " s"; "p-p_{ref} [MPa]"]);
	end
end

function PlotMirroredFaceData(XMesh, YMesh, ZMesh, plotData, frameData, zRef, defScale)
	PlotNodeData(XMesh, YMesh, ZMesh, plotData, frameData{1}, frameData{2}, frameData{3} - zRef, defScale);
	PlotNodeData(XMesh, -YMesh, ZMesh, plotData, frameData{1}, -frameData{2}, frameData{3} - zRef, defScale);
end