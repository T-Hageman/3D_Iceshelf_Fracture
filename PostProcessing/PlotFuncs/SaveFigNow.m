function SaveFigNow(fg, sname, HFig, WFig, hasColorbar, cb)
	fprintf(sname+"  ")
	ax = fg.CurrentAxes;
	ax.FontSize = 8;
	if (WFig==true || WFig==false)
		if (WFig)
			figSize = [16 HFig];
		else
			figSize = [8 HFig];
		end
	else
		figSize = [WFig HFig];
	end
	fg.Units = 'centimeters';
	fg.Position = [2 2 figSize];
	if (hasColorbar)
		cb.Position(1) = 0.85;
		cb.Position(2) = 0.1;
		cb.Position(4) = 0.65;
		if(HFig==5)
			ax.Position(1) = 0.10;
			ax.Position(2) = 0.20;
			ax.Position(3) = 0.70;
			ax.Position(4) = 0.70;
		else
			ax.Position(1) = 0.05;
			ax.Position(2) = 0.05;
			ax.Position(3) = 0.75;
			ax.Position(4) = 0.85;
		end
	end
	set(fg,'color','w');

	drawnow();
	print(fg, sname + ".eps", '-depsc', '-r1200');
end
