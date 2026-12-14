function PlotNodeData(X, Y, Z, data, dx, dy, dz, defScale)
	order = [1 2 4 3];
	Xel = X(order, :) + defScale * dx(order, :);
	Yel = Y(order, :) + defScale * dy(order, :);
	Zel = Z(order, :) + defScale * dz(order, :);
	dataEl = data(order, :)*1000;
	patch(Xel, Yel, Zel, dataEl, 'EdgeColor', 'interp', 'FaceColor', 'interp','LineWidth', 0.1);
end
