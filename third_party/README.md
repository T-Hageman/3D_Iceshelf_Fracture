# Third-party code

The original code in this repository is under the [MIT licence](../LICENSE). The items below are by other authors and keep their own terms.

## Downloaded separately (mesh generation)

These packages are not included. Download them as described in the [main README](../README.md#2-generate-the-meshes).

- **Meshpart v1.1**, pinned to commit [`22a5ca2`](https://github.com/YingzhouLi/meshpart/tree/22a5ca28c83b22c98a01904527e8cd61786d7c70). The package contains both MIT and Xerox notices; the Xerox code is licensed for research and evaluation. See the [upstream licence](https://github.com/YingzhouLi/meshpart/blob/22a5ca28c83b22c98a01904527e8cd61786d7c70/LICENSE).
- **IGA-FEM v2** by Vinh Phu Nguyen, Cosmin Anitescu and collaborators, which supplies `nurbs-util/bezierExtraction.m` and NURBS Toolbox 1.3.5. The IGA-FEM project lists a Creative Commons Attribution licence; the NURBS Toolbox files are under the GNU GPL version 2 or later, with notices in `nurbs-geopdes/` of the archive. See the [project page](https://sourceforge.net/projects/cmcodes/).

## Included

- `IceFEM/Physics/Visualisation/stb_image.h`: stb_image v2.30 by Sean Barrett, available under the MIT licence or as public domain (notice at the end of the file). It is only compiled into the optional VTK visualization.
- `PostProcessing/PlotFuncs/distinguishable_colors.m`: by Timothy E. Holy, BSD licence ([notice](../PostProcessing/PlotFuncs/distinguishable_colors-LICENSE.txt), [MATLAB File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/29702-generate-maximally-perceptually-distinct-colors)).
- `PostProcessing/PlotFuncs/plotsparsemarker.m`: adapted from `plotsparsemarkers` by Jacob C. Jonsson, BSD licence ([notice](../PostProcessing/PlotFuncs/plotsparsemarker-LICENSE.txt), [MATLAB File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/37165-plotsparsemarkers)). Only the function name was changed.
