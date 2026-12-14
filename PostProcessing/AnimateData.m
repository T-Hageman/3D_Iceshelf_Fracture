function AnimateData(resultsRoot, outputDir, selection)
%ANIMATEDATA Export the paper figures as EPS panels.
    codeDir = fileparts(mfilename('fullpath'));
    repoDir = fileparts(codeDir);
    if nargin < 1 || isempty(resultsRoot)
        resultsRoot = fullfile(repoDir, 'Results_Sweep');
    end
    if nargin < 2 || isempty(outputDir)
        outputDir = fullfile(repoDir, 'Figures');
    end
    if nargin < 3
        selection = "all";
    end
    selection = validatestring(selection, {'all', 'lines', 'frames', 'reference'});
    addpath(fullfile(codeDir, 'PlotFuncs'));
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    if ismember(selection, {'all', 'frames'})
        panels = readtable(fullfile(repoDir, 'paper', 'snapshot_panels.csv'), 'TextType', 'string');
        PlotFigures(panels, resultsRoot, outputDir);
    end
    if ismember(selection, {'all', 'lines', 'reference'})
        referenceDir = fullfile(repoDir, 'paper', 'reference');
        PlotLineFigures(resultsRoot, outputDir, referenceDir, strcmp(selection, 'reference'));
    end
end
