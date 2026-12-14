function mesh = create_anchors_3D(p, C0Repeats, LX, LY, LZ, dx, nRef, nPerLayer) %#ok<INUSD>
    %% NOT YET SUPPORTING C0Repeats > 1
    C0Repeats = 1;

    %% polynomial order
    mesh.p = p;
    mesh.C0Repeats = C0Repeats;

	mesh.Lx = LX;
	mesh.Ly = LY;
    mesh.Lz = LZ;

    tic
    %%  parameter mapping
    mesh = get_int_to_par(mesh, dx, nRef, nPerLayer);

    %%  knot vectors used for mesh
    [knotsx, knotsy, knotsz] = get_knot_arrays(mesh, nRef);
    
    %%  locations for cp's
    [xlocs, ylocs, zlocs] = cp_locations(mesh, knotsx, knotsy, knotsz);
    fprintf("Generated mesh layout in %.2f seconds\n", toc);

    %% create anchors
    nAnchors = 0;
    for r = 1:(nRef+1)
        nx = nPerLayer;
        if (r==1)
            nx = nPerLayer+1;
        elseif (r==nRef+1)
            nx = length(knotsx{1}) - nPerLayer*(nRef)-1;
        end
        nAnchors = nAnchors + nx * length(knotsy{r}) * length(knotsz{r});
    end

    mesh.Nodes = zeros(nAnchors, 3);
    mesh.knot_ind_x = zeros(nAnchors, p+2);
    mesh.knot_ind_y = zeros(nAnchors, p+2);
    mesh.knot_ind_z = zeros(nAnchors, p+2);
    mesh.knot_par_x = zeros(nAnchors, p+2);
    mesh.knot_par_y = zeros(nAnchors, p+2);
    mesh.knot_par_z = zeros(nAnchors, p+2);

    an = 0;
    RefLevel = 1;
    RefCounter = 0;
    for i=1:length(knotsx{1})
        kx = knotsx{1}(i,:);
        x = xlocs{1}(i);
        for j=1:length(knotsy{RefLevel})
            ky = knotsy{RefLevel}(j,:);
            y = ylocs{RefLevel}(j);
            for k=1:length(knotsz{RefLevel})
                kz = knotsz{RefLevel}(k,:);
                z = zlocs{RefLevel}(k);

                an=an+1;
                mesh.knot_ind_x(an,:) = kx;
                mesh.knot_ind_y(an,:) = ky; 
                mesh.knot_ind_z(an,:) = kz; 

                mesh.knot_par_x(an,:) = mesh.ind_to_par{1}(2,kx);
                mesh.knot_par_y(an,:) = mesh.ind_to_par{2}(2,ky);
                mesh.knot_par_z(an,:) = mesh.ind_to_par{3}(2,kz);
                
                mesh.Nodes(an,:) = [x, y, z];
            end
        end

        RefCounter = RefCounter + 1;
        if (RefCounter == nPerLayer) && (RefLevel < nRef+1)
            RefLevel = RefLevel + 1;
            RefCounter = 0;
        end
    end

    % delete unused nodes
    mesh.Nodes(an+1:end,:) = [];
    mesh.knot_ind_x(an+1:end,:) = [];
    mesh.knot_ind_y(an+1:end,:) = [];
    mesh.knot_ind_z(an+1:end,:) = [];
    mesh.knot_par_x(an+1:end,:) = [];
    mesh.knot_par_y(an+1:end,:) = [];
    mesh.knot_par_z(an+1:end,:) = [];

    mesh.Weights = ones(size(mesh.Nodes,1),1);
end

function mesh = get_int_to_par(mesh, dx, nRef, nPerLayer)
    %% get mapping from index to parametric space, indicating the element boundaries

    mesh.ind_to_par{1} = [];
    mesh.ind_to_par{2} = [];
    mesh.ind_to_par{3} = [];

    % y and z direction: uniform
    dxMin = dx/(2^nRef);
    Ny = ceil(mesh.Ly/dxMin);
    Nz = ceil(mesh.Lz/dxMin);

    %y direction
    loc = 0;
    ind_to_par_y = zeros(0,0);
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_y(:,loc) =[loc; 0];
    end
               
    for i=1:Ny-1                  
        for j=1:mesh.C0Repeats
            loc=loc+1;
            ind_to_par_y(1,loc) = loc;
            ind_to_par_y(2,loc) = i/(Ny);
        end
    end
    
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_y(:,loc) =[loc; 1];
    end
    mesh.ind_to_par{2} = ind_to_par_y;

    %z direction
    loc = 0;
    ind_to_par_z = zeros(0,0);
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_z(:,loc) =[loc; 0];
    end

    for i=1:Nz-1                  
        for j=1:mesh.C0Repeats
            loc=loc+1;
            ind_to_par_z(1,loc) = loc;
            ind_to_par_z(2,loc) = i/(Nz);
        end
    end
    
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_z(:,loc) =[loc; 1];
    end
    mesh.ind_to_par{3} = ind_to_par_z;

    % x direction, consider refinements
    dxSizes = dx./(2.^(nRef:-1:0))/mesh.Lx;
    xLoc = 0.0;

    loc = 0;
    ind_to_par_x = zeros(0,0);
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_x(:,loc) =[loc; 0];
    end

    % Refined layers
    for rl=1:nRef
        for i=1:nPerLayer     
            xLoc = xLoc + dxSizes(rl);             
            for j=1:mesh.C0Repeats
                loc=loc+1;
                ind_to_par_x(1,loc) = loc;
                ind_to_par_x(2,loc) = xLoc;
            end
        end
    end

    %Coarse layer
    nCoarse = floor((1-xLoc)/dxSizes(end));
    dxCoarse = (1-xLoc)/nCoarse;
    for i=1:nCoarse-1     
        xLoc = xLoc + dxCoarse;             
        for j=1:mesh.C0Repeats
            loc=loc+1;
            ind_to_par_x(1,loc) = loc;
            ind_to_par_x(2,loc) = xLoc;
        end
    end

    % final layer
    for i=1:floor(mesh.p/2)+1
        loc=loc+1;
        ind_to_par_x(:,loc) = [loc; 1];
    end
    mesh.ind_to_par{1} = ind_to_par_x;


    % disp("Generated uniform spacing in y and z directions")
    % disp("Index to parametric mapping in x direction:")
    % disp(mesh.ind_to_par{1})
    % disp("Index to parametric mapping in y direction:")
    % disp(mesh.ind_to_par{2})
    % disp("Index to parametric mapping in z direction:")
    % disp(mesh.ind_to_par{3})

    
end

function  [knotsx, knotsy, knotsz] = get_knot_arrays(mesh, nRef)

    ind_to_par_x = mesh.ind_to_par{1};
    ind_to_par_y = mesh.ind_to_par{2};
    ind_to_par_z = mesh.ind_to_par{3};
    p=mesh.p;

    % x direction
    knotsx = cell(1,1);
    knotsx{1} = zeros(0,0);
    DoNext = true;
    knotspan = 0;
    while DoNext==true
        knotspan = knotspan+1;
        knotRange = knotspan-1:1:knotspan+p;
        knotRange(knotRange<1) = 1;
        knotRange(knotRange>size(ind_to_par_x,2)) = size(ind_to_par_x,2);

        knotsx{1}(knotspan,:) = ind_to_par_x(1,knotRange);

        if (knotRange(end-1) == size(ind_to_par_x,2))
            DoNext = false;
        end
    end

    %% y direction, considering refinements
    knotsy = cell(nRef+1,1);
    SpanVec = ind_to_par_y;
    for r=1:nRef+1
        knotsy{r} = zeros(0,0);

        knotspan = 0;
        DoNext = true;
        while DoNext==true
            knotspan = knotspan+1;
            knotRange = knotspan-1:1:knotspan+p;
            knotRange(knotRange<1) = 1;
            knotRange(knotRange>size(SpanVec,2)) = size(SpanVec,2);

            knotsy{r}(knotspan,:) = SpanVec(1,knotRange);

            if (knotRange(end-1) == size(SpanVec,2))
                DoNext = false;
            end
        end
        SpanPre = SpanVec(:,SpanVec(2,:)==0);
        SpanPost = SpanVec(:,SpanVec(2,:)==1.0);
        SpanMid = SpanVec(:,SpanVec(2,:)>0 & SpanVec(2,:)<1.0);

        SpanMid = SpanMid(:,2:2:end);
        SpanVec = [SpanPre, SpanMid, SpanPost];
    end

    %% z direction, considering refinements
    knotsz = cell(nRef+1,1);
    SpanVec = ind_to_par_z;
    for r=1:nRef+1
        knotsz{r} = zeros(0,0);

        knotspan = 0;
        DoNext = true;
        while DoNext==true
            knotspan = knotspan+1;
            knotRange = knotspan-1:1:knotspan+p;
            knotRange(knotRange<1) = 1;
            knotRange(knotRange>size(SpanVec,2)) = size(SpanVec,2);

            knotsz{r}(knotspan,:) = SpanVec(1,knotRange);

            if (knotRange(end-1) == size(SpanVec,2))
                DoNext = false;
            end
        end
        SpanPre = SpanVec(:,SpanVec(2,:)==0);
        SpanPost = SpanVec(:,SpanVec(2,:)==1.0);
        SpanMid = SpanVec(:,SpanVec(2,:)>0 & SpanVec(2,:)<1.0);

        SpanMid = SpanMid(:,2:2:end);
        SpanVec = [SpanPre, SpanMid, SpanPost];
    end
end

function [xlocs, ylocs, zlocs] = cp_locations(mesh, knotsx, knotsy, knotsz)
    p = mesh.p;
    
    %% x-direction
    for i=1:length(knotsx)
        uKnot = [0 0 1 1];

        knotNums = unique(knotsx{i});
        u_add = mesh.ind_to_par{1}(2,knotNums);
		u_add = u_add(u_add~=0);
		u_add = u_add(u_add~=1);

        ControlP_in = zeros(2,2);
        ControlP_in(1,1) = 0.0;
        ControlP_in(1,2) = mesh.Lx;

        Nb1 = nrbmak(ControlP_in,uKnot);
        Nb1 = nrbdegelev(Nb1,p-1);    
        Nb1 =  nrbkntins(Nb1,u_add);
        
        xlocs{i} = Nb1.coefs(1,:); %#ok<AGROW>
    end
    
    %% y-direction
    for i=1:length(knotsy)
        uKnot = [0 0 1 1];

        knotNums = unique(knotsy{i});
        u_add = mesh.ind_to_par{2}(2,knotNums);
		u_add = u_add(u_add~=0);
		u_add = u_add(u_add~=1);

        ControlP_in = zeros(2,2);
        ControlP_in(1,1) = 0.0;
        ControlP_in(1,2) = mesh.Ly;

        Nb1 = nrbmak(ControlP_in,uKnot);
        Nb1 = nrbdegelev(Nb1,p-1);    
        Nb1 =  nrbkntins(Nb1,u_add);
        
        ylocs{i} = Nb1.coefs(1,:); %#ok<AGROW>
    end

    %% z-direction
    for i=1:length(knotsz)
        uKnot = [0 0 1 1];

        knotNums = unique(knotsz{i});
        u_add = mesh.ind_to_par{3}(2,knotNums);
		u_add = u_add(u_add~=0);
		u_add = u_add(u_add~=1);

        ControlP_in = zeros(2,2);
        ControlP_in(1,1) = 0.0;
        ControlP_in(1,2) = mesh.Lz;

        Nb1 = nrbmak(ControlP_in,uKnot);
        Nb1 = nrbdegelev(Nb1,p-1);    
        Nb1 =  nrbkntins(Nb1,u_add);
        
        zlocs{i} = Nb1.coefs(1,:); %#ok<AGROW>
    end

end

