function PlotFigures(panels, resultsRoot, outputDir)
% Render the original paper selections from solver HDF5 files.
    for caseId = unique(panels.case_id, 'stable').'
        casePanels = panels(panels.case_id == caseId, :);
        inputName = string(fullfile(resultsRoot, caseId));
        timeData = h5read(inputName + "/Results/TimeData.hdf5", "/TimeData");
        % Fields are saved every 10 steps as results_<step>.hdf5, and row k+1 of
        % TimeData holds step k. As in the paper, each saved step is labelled with
        % the time in row k, the step before it (see paper/snapshot_panels.csv).
        savedSteps = (10:10:size(timeData, 1)-1).';
        assert(~isempty(savedSteps), 'No saved steps for %s.', caseId);
        labelTimes = timeData(savedSteps, 1);
        % Vertical displacements are relative to the saved step closest to t = 0.
        [~, reference] = min(abs(labelTimes));
        referenceStep = savedSteps(reference);

        for row = 1:height(casePanels)
            panel = casePanels(row, :);
            [~, target] = min(abs(labelTimes - panel.label_time_s));
            step = savedSteps(target);

            switch panel.field
                case "ux_Y"
                    fg = PlotVolume(4, step, referenceStep, inputName);
                case "uz_Total"
                    fg = PlotVolume(12, step, referenceStep, inputName);
                case "Sw"
                    fg = PlotFace(4, step, inputName);
                case "h_crack"
                    fg = PlotFace(2, step, inputName);
                otherwise
                    error('Unknown field %s for %s.', panel.field, panel.panel);
            end

            print(fg, fullfile(outputDir, panel.panel + ".eps"), '-depsc', '-r1200');
            close(fg);
        end
    end
end

function fg = PlotFace(case_idx, idx, inputName)
    % Load mesh data, and correct z based on t0
    if case_idx == 2
        XMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_u/X");
        YMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_u/Y");
        ZMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_u/Z");
    else
        XMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_p/X");
        YMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_p/Y");
        ZMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Front_p/Z");
    end

    H = max(max(ZMesh(:)));
    
    data{5} = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Front_u/hCrack");
    data{1} = 0.0*data{5};
    data{2} = 0.0*data{5};
    data{3} = 0.0*data{5};
    data{7} = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Front_p/Sw");

    crack = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Front_u/broken");

    fg = NewFigure(16, 4);
    RenderFaceFrame(case_idx, XMesh, YMesh, ZMesh, data, crack, 0.0*ZMesh, 0.0, 0.0);
    view(90, 0)

    hold on
    % Draw rectangle to indicate front face
    xPlot = [0; 0; 0; 0];
    yPlot = [-500; 500; 500; -500];
    zPlot = [0; 0; H; H];

    plot3(xPlot, yPlot, zPlot, 'k-', 'LineWidth', 1.0)

    cb = colorbar;
    colormap(jet)
    cb.Position(4) = 0.6;
    cb.Position(1) = 0.9;
	xl = ylabel('$y\;[\mathrm{m}]$', 'Interpreter','latex');
    yl = zlabel('$z\;[\mathrm{m}]$', 'Interpreter','latex');

    if case_idx == 2
        cb.Title.String = {"Crack","Opening","[mm]"};
    elseif case_idx == 4
        cb.Title.String = {"Water","Saturation","[-]"};
    end

    axis image
    set(fg, 'Color', 'w');
    title("")
    
    ax = gca;
    ax.FontSize = 8;
    ax.Position(1) = 0.075;


end

function fg = PlotVolume(case_idx, idx, t0idx, inputName)
    % Load mesh data, and correct z based on t0
    XMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Exterior_u/X");
    YMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Exterior_u/Y");
    ZMesh = h5read(inputName+"/Results/mesh_0.hdf5", "/Exterior_u/Z");

    % crop x>1000
    YMesh(XMesh>1000) = nan;
    ZMesh(XMesh>1000) = nan;
    XMesh(XMesh>1000) = nan;

    Z0 = h5read(inputName+"/Results/results_"+num2str(t0idx)+".hdf5", "/Exterior_u/uz");

    % Load state data
    dx{1} = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Exterior_u/ux");
    dx{2} = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Exterior_u/uy");
    dx{3} = h5read(inputName+"/Results/results_"+num2str(idx)+".hdf5", "/Exterior_u/uz") - Z0;

    fg = NewFigure(16, 7);
    RenderVolumeFrame(case_idx, XMesh, YMesh, ZMesh, dx, 1e4);
    ax = gca;
    ax.FontSize = 8;
    ax.XTick = -1000:250:1000;
    ax.YTick = -500:500:500;
    ax.ZTick = -200:100:200;

    colormap(jet);
    cb = colorbar();
    if case_idx == 6 || case_idx == 12
        cb.Title.String = {"Vertical","Displacement","[mm]"};
        clim([-15 15])
    else
        cb.Title.String = {"Horizontal (x)","Displacement","[mm]"};
        clim([0, 2.5])
    end
    
    cb.Position(1) = 0.9;
    cb.Position(4) = 0.6;

    axis image
    camlight
    lighting gouraud
    view(3)
    hx = xlabel('$x\;[\mathrm{m}]$', 'Interpreter','latex');
    hy = ylabel('$y\;[\mathrm{m}]$', 'Interpreter','latex');
    hz = zlabel('$z\;[\mathrm{m}]$', 'Interpreter','latex');
    set(fg, 'Color', 'w');

	YL = ylim();
	if YL(1)<-100
		hx.Position = [375, -550, 10];
		hy.Position = [-90, -40, 0];
		hz.Rotation = 0;
		hz.Position = [0, 580, -10];
	else
		zmin = zlim(); zmin = zmin(1);
		hx.Position = [400, -90, zmin];
		hy.Position = [-20, 250, zmin];
		hz.Rotation = 0;
		hz.Position = [0, 580, -10];
	end
end

function fg = NewFigure(width, height)
    % Size in cm. An invisible figure keeps this size, whatever the window manager.
    fg = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 10 width height]);
end
