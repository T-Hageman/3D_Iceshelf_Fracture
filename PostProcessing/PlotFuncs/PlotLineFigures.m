function PlotLineFigures(resultsRoot, outputDir, referenceDir, useReference)
    rates = ["0.0", "1e-10", "1.5e-10"];
    labels = ["0", "1\cdot10^{-10}", "1.5\cdot10^{-10}"];
    markers = {'o', 'x', 'v'};
    % Blue, red, green: the output of distinguishable_colors(3) used for the paper.
    colors = [0 0 1; 1 0 0; 0 1 0];
    yLabels = ["$\mathrm{Crack}\;\mathrm{opening}\;\mathrm{height}\;[\mathrm{mm}]$", ...
        "$\mathrm{Pressure}/\rho g\;[\mathrm{m}]$", ...
        "$A_{\mathrm{crack}}/H\;[\mathrm{m}]$"];

    for H = [100, 200]
        if H == 100
            figureNumbers = [5, 6, 7];
            timeLimit = 3600;
        else
            figureNumbers = [14, 15, 16];
            timeLimit = 7200;
        end

        figures = gobjects(1,3);
        axesList = gobjects(1,3);
        lines = gobjects(numel(rates),3);
        area = [];
        for quantity = 1:3
            figures(quantity) = figure('Visible', 'off');
            axesList(quantity) = axes(figures(quantity));
            hold(axesList(quantity), 'on');
            xlabel(axesList(quantity), '$\mathrm{time}\;[\mathrm{s}]$', 'Interpreter', 'latex');
            ylabel(axesList(quantity), yLabels(quantity), 'Interpreter', 'latex');
        end

        for i = 1:numel(rates)
            caseId = "H_" + H + "_strainRate_" + rates(i) + "_Q_in0.1";
            if useReference
                data = readmatrix(fullfile(referenceDir, caseId + ".csv"));
            else
                path = fullfile(resultsRoot, caseId, 'Results', 'TimeData.hdf5');
                raw = h5read(path, '/TimeData');
                data = raw(:, [1, 4, 6, 10]);
            end
            time = data(:,1);
            values = [1000*data(:,3), data(:,4)/(9.81*1030), 2*data(:,2)/H];
            area = [area; values(time >= 60 & isfinite(values(:,3)), 3)]; %#ok<AGROW>
            label = "$\dot{\varepsilon}_\mathrm{ext}=" + labels(i) + "\;\mathrm{s}^{-1}$";
            for quantity = 1:3
                lines(i,quantity) = plot(axesList(quantity), time, values(:,quantity), ...
                    'Color', colors(i,:), 'LineWidth', 1.5, 'DisplayName', label);
            end
        end

        ylim(axesList(1), [0, 10]);
        ylim(axesList(2), [-5, 25]);
        if ~isempty(area)
            bounds = [min(area), max(area)];
            if bounds(1) == bounds(2)
                bounds = bounds + [-1, 1] * max(1e-9, 0.05 * max(abs(bounds(1)), 1.0));
            end
            ylim(axesList(3), bounds);
        end
        for quantity = 1:3
            if quantity == 3
                xlim(axesList(quantity), [0, 7200]);
            else
                xlim(axesList(quantity), [0, timeLimit]);
            end
            lgd = legend(axesList(quantity), 'Location', 'southoutside', ...
                'NumColumns', 2, 'Interpreter', 'latex');
            plotsparsemarker(lines(:,quantity), lgd, markers);
            SaveFigNow(figures(quantity), fullfile(outputDir, "Fig" + figureNumbers(quantity)), ...
                8, 8, false, []);
            close(figures(quantity));
        end
    end
end
