
function RenderVolumeFrame(outputIdx, XMesh, YMesh, ZMesh, frameData, defScale)
	%% 1-3: X View
	if outputIdx == 1
		PlotNodeData(-XMesh, YMesh, ZMesh, -frameData{1}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{1}, frameData{1}, frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 2
		PlotNodeData(-XMesh, YMesh, ZMesh, -frameData{2}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, YMesh, ZMesh, -frameData{2}, frameData{1}, frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 3
		PlotNodeData(-XMesh, YMesh, ZMesh, frameData{3}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{3}, frameData{1}, frameData{2}, frameData{3}, defScale);
	%% 4-6: Y View
	elseif outputIdx == 4
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{1}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, frameData{1}, frameData{1}, -frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 5
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{2}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, -frameData{2}, frameData{1}, -frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 6
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{3}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, frameData{3}, frameData{1}, -frameData{2}, frameData{3}, defScale);
	%% 7-9 full view
	elseif outputIdx == 7
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{1}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, frameData{1}, frameData{1}, -frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, YMesh, ZMesh, -frameData{1}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, -YMesh, ZMesh, -frameData{1}, -frameData{1}, -frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 8
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{2}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, -frameData{2}, frameData{1}, -frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, YMesh, ZMesh, frameData{2}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, -YMesh, ZMesh, -frameData{2}, -frameData{1}, -frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 9
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{3}, frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(XMesh, -YMesh, ZMesh, frameData{3}, frameData{1}, -frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, YMesh, ZMesh, frameData{3}, -frameData{1}, frameData{2}, frameData{3}, defScale);
		PlotNodeData(-XMesh, -YMesh, ZMesh, frameData{3}, -frameData{1}, -frameData{2}, frameData{3}, defScale);
	%% 10-12: only simulated domain
	elseif outputIdx == 10
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{1}, frameData{1}, frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 11
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{2}, frameData{1}, frameData{2}, frameData{3}, defScale);
	elseif outputIdx == 12
		PlotNodeData(XMesh, YMesh, ZMesh, frameData{3}, frameData{1}, frameData{2}, frameData{3}, defScale);
	end
end