classdef (Abstract) MFScell < handle
    %MFScell Containerized representation of cell definition
    %   Holds all interface and media information and is used to generate
    %     the discretization points for surfaces, cell boxes, artificial
    %     radiation surfaces, proxy sources, and surface sources.
    %   Computes the matrixes that satisfy the general solution
    %
    %       [ A  B  0 ]   [ f ]
    %       [ P  Q  0 ] = [ 0 ]
    %       [ Z  V  W ]   [ 0 ]
    %
    %   Where the following conditions are satisfied
    %     1) Dirichlet boundary conditions
    %         Ac + Bd      = f
    %     2) Quasi-periodicity conditions
    %         Pc + Qd      = 0
    %     3) Radiation conditions
    %         Zc + Vd - Wa = 0
    %  For c, d, a coefficients minimizing the conditions.
    %
    %  Note: The cell is assumed to be of unit width and centered at the
    %    origin x=0, y=0.

    properties
        media      % cellarray holding Medium objects
        interfaces % cellarray holding Interface objects
        width      % width of the cell in the x- and y-directions
        bdist      % Radiation boundary distance away from outer interface(s)
        dirichlet  % dirichlet/neumann condition for bottommost interface
        nlayer     % Number of layers in the MFS cell
        nsurf      % Number of interfaces in the MFS cell
        nrads      % Number of radiation surfaces
        nsrfpts    % nsrfpts^2 points per interface
        nsrcpts    % nsrcpts^2 points per source 
        nboxpts    % nboxpts^2 points per layer box wall
        nprxpts    % nprxpts^2 points per proxy sphere
        nradpts    % nradpts^2 points per radiation interface
        surfaces   % cellarray holding Surface objects
        sources    % cellarray holding Source objects
        boxes      % cellarray holding Box objects
        proxies    % cellarray holding Proxy objects
        ceiling    % MFS cell ceiling Radsurf object
        floor      % MFS cell floor Radsurf object
        waveform   % Waveform object defining the incoming waveform
        Amat       % Interactions between surface points and source points
        Bmat       % Interactions between surface points and proxy points
        Pmat       % Interactions between box points and source points
        Qmat       % Interactions between box points and proxy points
        Zmat       % Interactions between radiation points and source points
        Vmat       % Interactions between radiation points and proxy points
        Wmat       % Scattering Bragg modes from radiation points
        coefs      % struct holding MFS solution coefficients
    end

    properties (Dependent)
        top        % z-value for the top of the entire cell
        bottom     % z-value for the bottom of the entire cell
        height     % height of entire cell (top-bottom)
        centers    % z-values for the center of each media
    end
    
    methods (Abstract)
        [inc,scat] = evaluateAt(obj, points)
        computeAmatrix(obj)
        computeBmatrix(obj)
        computePmatrix(obj)
        computeQmatrix(obj)
        computeZmatrix(obj)
        computeVmatrix(obj)
        computeWmatrix(obj, args)
        f = computeRHS(obj)
        extractCoefs(obj, soln, QP)
    end
    
    methods
        function obj = MFScell(layout, args)
            arguments; layout; args.width=1; args.bdist=1; end
            obj.width      = args.width;
            obj.bdist      = args.bdist;
            obj.dirichlet  = mod(width(layout),2) == 0;
            obj.interfaces = layout(2:2:end);
            obj.media      = layout(1:2:end);
            obj.nlayer     = width(obj.media);
            obj.nsurf      = width(obj.interfaces);
            obj.nrads      = 2 - obj.dirichlet;

            % Validate the input
            if ~isa(layout, 'cell'); error("layout must be a cellarray."); end
            if ~(args.width>0); error("MFS cell width must be greater than 0."); end
            if ~(args.bdist>0); error("MFS cell boundary distance must be greater than 0."); end
            if ~(obj.nsurf>=1); error('MFS cell requires at least one Interface.'); end
            if ~(obj.nlayer>=1); error('MFS cell requires at least one Medium.'); end
            if ~all(cellfun(@(x) isa(x, 'Medium'), obj.media))
                error('media cellarray contains non-Medium objects.');
            end
            if ~all(cellfun(@(x) isa(x, 'Interface'), obj.interfaces))
                error('interface cellarray contains non-Interface objects.');
            end
            if ~issorted(cellfun(@(x) x.zpos, obj.interfaces), 'strictdescend')
                error('MFS cell interfaces are not vertically separable.');
            end

            % Bookend Interfaces to the MFS cell to represent the cell boundaries
            ceiling = Interface(zpos=obj.interfaces{1}.zpos + obj.bdist);
            obj.interfaces = [{ceiling}, obj.interfaces];
            if ~obj.dirichlet
                floor = Interface(zpos=obj.interfaces{end}.zpos - obj.bdist);
                obj.interfaces = [obj.interfaces, {floor}];
            end

            % Print the construction
            fprintf("Dirichlet: " + obj.dirichlet + "\n");
            fprintf("Cell Width: " + obj.width + "\n");
            fprintf("Boundary distance: " + obj.bdist + "\n");

            fprintf("Ceiling: [zpos=" + (obj.interfaces{1}.zpos) + "]\n");
            for i=1:obj.nsurf
                fprintf("Medium " + i + ": [eps=" + obj.media{i}.eps + ...
                                         ", mu=" + obj.media{i}.mu + "]\n");
                fprintf("Interface " + i + ": [zpos=" + obj.interfaces{i+1}.zpos + ...
                                             " fdef=" + obj.interfaces{i+1}.text + "]\n");
            end
            if ~obj.dirichlet
                fprintf("Medium " + (i+1) + ": [eps=" + obj.media{i+1}.eps + ...
                                         ", mu=" + obj.media{i+1}.mu + "]\n");
                fprintf("Floor:   [zpos=" + (obj.interfaces{end}.zpos) +"]\n");
            end

            % Initialize cellarrays
            obj.surfaces = cell(1,obj.nsurf);
            obj.boxes    = cell(1,obj.nlayer);
            obj.proxies  = cell(1,obj.nlayer);
            obj.sources  = cell(1,obj.nsurf);

            % Initialize solution matrices
            obj.Amat = cell(obj.nsurf,  obj.nlayer);
            obj.Bmat = cell(obj.nsurf,  obj.nlayer);
            obj.Pmat = cell(obj.nlayer, obj.nlayer);
            obj.Qmat = cell(obj.nlayer, obj.nlayer);
            obj.Zmat = cell(obj.nrads,  obj.nlayer);
            obj.Vmat = cell(obj.nrads,  obj.nlayer);
            obj.Wmat = cell(obj.nrads,  obj.nrads);
        end

        function top = get.top(obj)
            % Get the z-position of the top of the MFS cell
            top = obj.interfaces{1}.zpos;
        end

        function bottom = get.bottom(obj)
            % Get the z-position of the bottom of the MFS cell
            bottom = obj.interfaces{end}.zpos;
            if obj.dirichlet; bottom = bottom - 0.5; end
        end

        function height = get.height(obj)
            % Get the total height of the cell
            height = obj.top - obj.bottom;
        end

        function centers = get.centers(obj)
            if any(cellfun(@isempty, obj.proxies))
                error("Cannot calculate centers without proxies built."); 
            end
            centers = cellfun(@(x) x.zpos, obj.proxies);
        end

        function setWaveform(obj, args)
            arguments; obj; args.theta=0; args.phi=3*pi/4; args.omega=1; end
            fprintf("Waveform: [theta=" + args.theta + ...
                    ", phi=" + args.phi + ...
                    ", omega=" + args.omega + "]\n");
            obj.waveform = Waveform(obj.media, theta=args.theta, ...
                                    phi=args.phi, omeg=args.omega);
        end

        function buildSources(obj, args)
            arguments; obj; args.npts=18; args.offset=0.05; args.orient='fixed'; args.theta=0; end
            fprintf("Interface sources: [npts=" + args.npts + ...
                    ", offset=" + args.offset + "]\n");
            obj.nsrcpts = args.npts;
            for i=1:obj.nsurf
                obj.sources{i} = Source(obj.interfaces{i+1}, npts=args.npts, ...
                                        offset=args.offset, orient=args.orient, ...
                                        theta=args.theta);
            end
        end

        function buildSurfaces(obj, args)
            arguments; obj; args.sratio=1.1; args.theta=0; end
            if ~args.sratio>1; error('Target points ratio must be greater than 1.'); end
            if isempty(obj.nsrcpts); error('Number of source points is not defined.'); end
            obj.nsrfpts = ceil(args.sratio*obj.nsrcpts);
            fprintf("Interface targets: [sratio=" + args.sratio + "]" + ...
                    " => npts=" + obj.nsrfpts + "\n");
            for i=1:obj.nsurf
                obj.surfaces{i} = Surface(obj.interfaces{i+1}, npts=obj.nsrfpts, theta=args.theta);
            end
        end

        function buildBoxes(obj, args)
            arguments; obj; args.npts=20; args.offset=0; args.cheby=false; end
            fprintf("Media boundary targets: [npts=" + args.npts + ...
                    ", offset=" + args.offset + ...
                    ", cheby=" + args.cheby + "]\n");
            obj.nboxpts = args.npts;
            for i=1:obj.nlayer
                obj.boxes{i} = Box(obj.interfaces{i}, obj.interfaces{i+1}, ...
                                   npts=args.npts, offset=args.offset, cheby=args.cheby);
            end
        end

        function buildProxies(obj, args)
            arguments; obj; args.npts=20; args.radius=1.5; args.fib=true; args.adaptive=false; end
            fprintf("Proxy sources: [npts=" + args.npts + ...
                    ", radius=" + args.radius + ", fib=" + args.fib + ...
                    ", adaptive=" + args.adaptive + "]\n");
            obj.nprxpts = args.npts;
            for i=1:obj.nlayer
                zpos = (obj.interfaces{i}.zpos+obj.interfaces{i+1}.zpos)/2;
                obj.proxies{i} = Proxy(npts=args.npts, rtheta=args.radius, ...
                                       rphi=args.radius, fib=args.fib, zpos=zpos);
            end
        end

        function buildRadSurfs(obj, args)
            arguments; obj; args.npts=20; args.cheby=false; end
            fprintf("Radiation targets: [npts=" + args.npts + ...
                    ", cheby=" + args.cheby + "]\n");
            obj.nradpts = args.npts;
            obj.ceiling = Radsurf(obj.interfaces{1}, npts=args.npts, cheby=args.cheby, upward=true);
            if ~obj.dirichlet
                obj.floor = Radsurf(obj.interfaces{end}, npts=args.npts, cheby=args.cheby);
            end
        end

        function draw(obj, args)
            arguments
                obj;
                args.surfaces=true;
                args.sources=true;
                args.boxes=true;
                args.radsurfs=true;
                args.proxies=true;
                args.waveform=true;
                args.extended=false; % Draw the surface into neighboring cells
                args.components=false; % Draw component vectors
            end
            figure

            % Draw Surfaces
            if args.surfaces
                for i=1:obj.nsurf
                    if ~args.extended
                        obj.surfaces{i}.draw()
                    else
                        for k=-1:1; for j=-1:1; obj.surfaces{i}.draw(shift=[k j 0]); end; end
                    end
                end
            end

            % Draw Sources
            if args.sources
                for i=1:obj.nsurf
                    obj.sources{i}.draw(U=~(obj.dirichlet && i==obj.nsurf), vectors=args.components);
                end
            end
            
            % Draw Boxes
            if args.boxes
                for i=1:obj.nlayer
                    obj.boxes{i}.draw(normals=args.components);
                end
            end

            % Draw Proxies
            if args.proxies
                for i=1:obj.nlayer
                    obj.proxies{i}.draw(vectors=args.components);
                end
            end

            % Draw Radsurfs
            if args.radsurfs
                obj.ceiling.draw(normals=args.components);
                if ~obj.dirichlet
                    obj.floor.draw(normals=args.components);
                end
            end

            % Wavevectors
            if args.waveform
                obj.waveform.draw(tail=obj.interfaces{1}.zpos+1);
            end
            
            % Adjust the plot
            xlabel('x'); ylabel('y'); zlabel('z');
            title("MFS Cell Representation");
            axis equal; axis xy; axis tight;
            view(45, 45);
        end

        function computeMatrices(obj, args)
            arguments; obj; args.bragg=10; end
            start=tic;

            % Compute all matrices in sequence
            obj.computeAmatrix();
            obj.computeBmatrix();
            obj.computePmatrix();
            obj.computeQmatrix();
            obj.computeZmatrix();
            obj.computeVmatrix();
            obj.computeWmatrix(bragg=args.bragg);
            
            % Print
            fprintf("All matrices computed in " + toc(start) + "s\n");
        end

        function solve(obj, args)
            arguments; obj; args.method="mldivide"; args.sparse=false; end
             if ~ismember(args.method, ["mldivide", "lsqminnorm", "lsqr", "pinv"])
                error("Method must be 'mldivide', 'lsqminnorm', 'lsqr', or 'pinv'.");
            end
            if isempty(obj.Amat{1,1}); error('A matrix has not been filled.'); end
            if isempty(obj.Bmat{1,1}); error('B matrix has not been filled.'); end
            if isempty(obj.Pmat{1,1}); error('P matrix has not been filled.'); end
            if isempty(obj.Qmat{1,1}); error('Q matrix has not been filled.'); end
            if isempty(obj.Zmat{1,1}); error('Z matrix has not been filled.'); end
            if isempty(obj.Vmat{1,1}); error('V matrix has not been filled.'); end
            if isempty(obj.Wmat{1,1}); error('W matrix has not been filled.'); end
            tic; fprintf("Computing Schur complements... ")
            
            % Create proxy matrices to compute Schur complements onto
            ZERO1 = zeros(size(obj.Amat{1,1},1), size(obj.Wmat{1,1},2));
            ZERO2 = zeros(size(obj.Pmat{1,1},1), size(obj.Wmat{1,1},2));

            % Row/Column swap to squeeze Z,V,W into B,C,Q.
            obj.Bmat{1,1}     = [obj.Bmat{1,1} ZERO1];
            obj.Pmat{1,1}     = [obj.Pmat{1,1}; obj.Zmat{1,1}];
            obj.Qmat{1,1}     = [obj.Qmat{1,1} ZERO2;
                                 obj.Vmat{1,1} obj.Wmat{1,1}];
            if ~obj.dirichlet
                obj.Bmat{end,end} = [obj.Bmat{end,end} ZERO1];
                obj.Pmat{end,end} = [obj.Pmat{end,end}; obj.Zmat{end,end}];
                obj.Qmat{end,end} = [obj.Qmat{end,end} ZERO2;
                                     obj.Vmat{end,end} obj.Wmat{end,end}];
            end

            % Free up memory
            clear ZERO1 ZERO2
            obj.Zmat = cell(obj.nrads, obj.nlayer);
            obj.Vmat = cell(obj.nrads, obj.nlayer);
            obj.Wmat = cell(obj.nrads, obj.nrads);

            % Calculate pseudoinverses and Schur complement
            QP=cell(obj.nlayer,1);
            for l=1:size(QP,1)
                QP{l} = obj.Qmat{l,l}\obj.Pmat{l,l};
                obj.Qmat{l,l} = []; % clear Qmat
                obj.Pmat{l,l} = []; % clear Pmat
            end
            for s=1:obj.nsurf
                for l=s:min(s+1,obj.nlayer)
                    obj.Amat{s,l} = obj.Amat{s,l} - obj.Bmat{s,l}*QP{l};
                    obj.Bmat{s,l} = []; % clear Bmat
                end
            end
            fprintf("fit in " + toc + "s\n"); 

            % Backslash solve with incident wave
            tic; fprintf("Computing MFS coefficients... ");
            f = obj.computeRHS();
            if args.method == "lsqminnorm"
                soln = lsqminnorm(sparse(cell2mat(obj.Amat)), f);
            elseif args.method == "lsqr"
                [soln, ~] = lsqr(sparse(cell2mat(obj.Amat)), f, 1e-6, 500);
            elseif args.method == "pinv"
                soln = pinv(sparse(cell2mat(obj.Amat)))*f;
            else % mldivide
                soln = sparse(cell2mat(obj.Amat))\f;
            end
            obj.Amat = cell(obj.nsurf, obj.nlayer); % clear Amat
            obj.extractCoefs(soln, QP);

            % Print
            fprintf("solved in " + toc + "s\n");
        end

        function [mesh, field] = evaluateVPlane(obj, args)
            % Evaluate a 2D slice of the 3D cell in the vertical plane. The
            % slice can either be on the X or Y axis, and the z-range is
            % fixed to the geometry of the cell. The free axis is specified
            % Returns a 3x1 cell for the mesh and the field solution.
            arguments; obj; args.dh=0.05; args.axis="X"; args.slice=1;
                args.lim=[-0.5,0.5]; end;
            if ~ismember(args.axis, ["X", "Y"])
                error("Axis must be 'X' or 'Y'");
            end
            xyts  = linspace(args.lim(1), args.lim(2), (args.lim(2)-args.lim(1))/args.dh+1);
            zts   = linspace(obj.bottom, obj.top, (obj.top-obj.bottom)/args.dh);
            [xypts,spts,zpts] = meshgrid(xyts,args.slice,zts);
            if args.axis=="Y"; xpts=xypts; ypts=spts; else; xpts=spts; ypts=xypts; end
            X=squeeze(xpts); Y=squeeze(ypts); Z=squeeze(zpts);
            [inc,scat] = obj.evaluateAt([X(:) Y(:) Z(:)]);
            field = inc + scat;
            field = reshape(squeeze(field), height(X), width(Y), []);
            mesh.X=X; mesh.Y=Y; mesh.Z=Z;
        end

        function [mesh, field] = evaluateHPlane(obj, args)
            % Evaluate a 2D slice of the 3D cell in the xy plane. The
            % slice in the z-plane must fall inside the cell geometry. Both
            % the xlim and ylim must be specified using xlim and ylim
            % arguments. Returns a 3x1 cell for the mesh and the field 
            % solution for that mesh.
            arguments; obj; args.dh=0.05; args.slice=1;
                args.xlim=[-0.5,0.5]; args.ylim=[-0.5,0.5]; end;
            xts = linspace(args.xlim(1), args.xlim(2), (args.xlim(2)-args.xlim(1))/args.dh+1);
            yts = linspace(args.ylim(1), args.ylim(2), (args.ylim(2)-args.ylim(1))/args.dh+1);
            [xpts, ypts, zpts] = meshgrid(xts,yts,args.slice);
            X=squeeze(xpts); Y=squeeze(ypts); Z=squeeze(zpts);
            [inc,scat] = obj.evaluateAt([X(:) Y(:) Z(:)]);
            field = inc + scat;
            field = reshape(squeeze(field), height(X), width(Y), []);
            mesh.X=X; mesh.Y=Y; mesh.Z=Z;
        end

        function [inc, scat] = evaluateFresnelAt(obj, points)
            % Evaluate a series of [Nx3] points in the space using Fresnel's
            % Equations and assuming that the cell geometry and field is a 
            % 2D representative and singular flat interface separating two media.
            % Returns both the incident and scattering fields as [Nx3] matrices.
            if obj.waveform.theta~=0; error('Incident wavevector must not have a polar angle.'); end
            if obj.nlayer ~= 2; error('Number of layers must be two.'); end
            if obj.surfaces{1}.intf.text ~= "Flat()"; error('Surface must be flat.'); end
            
            % Calculate using Fresnel's equation
            p_trans = asin(obj.waveform.k(1)/obj.waveform.k(2)*sin(obj.waveform.phi))+pi;
            U2      = obj.waveform.k(2)*[-sin(p_trans) 0 cos(p_trans)];
            reflect = (U2(3)-obj.waveform.U(3))/(U2(3)+obj.waveform.U(3));
            mask    = points(:,3) > obj.surfaces{1}.intf.zpos;
            above   = -reflect*exp(1i*(points*(obj.waveform.U.*[1,1,-1])'))*obj.waveform.E;
            below   = (1-reflect)*exp(1i*(points*(U2)'))*obj.waveform.E;
            inc     = (mask).*exp(1i*points*obj.waveform.U')*obj.waveform.E;
            scat    = (mask).*above + (1-mask).*below;
        end

        function [mesh, field] = evaluateFresnelPlane(obj, args)
            % Evaluate a 2D slice of the 3D cell in the vertical plane using
            % Fresnel's Equations. The slice can either be on the X or Y axis, 
            % and the z-range is fixed to the geometry of the cell. the free 
            % axis is specified with the lim argument. Returns a struct for
            % the mesh and the field solution for that mesh.
            arguments; obj; args.dh=0.05; args.axis="X"; args.slice=0;
                args.lim=[-0.5,0.5]; end;
            if ~ismember(args.axis, ["X", "Y"])
                error("Axis must be 'X' or 'Y'");
            end
            xyts = linspace(args.lim(1), args.lim(2), (args.lim(2)-args.lim(1))/args.dh+1);
            zts  = linspace(obj.bottom, obj.top, (obj.top-obj.bottom)/args.dh);
            [xypts,spts,zpts] = meshgrid(xyts,args.slice,zts);
            if args.axis=="Y"; xpts=xypts; ypts=spts; else; xpts=spts; ypts=xypts; end
            X=squeeze(xpts); Y=squeeze(ypts); Z=squeeze(zpts);
            [inc,scat] = obj.evaluateFresnelAt([X(:), Y(:), Z(:)]);
            field = inc + scat;
            field = reshape(field, height(X), width(Y), []);
            mesh.X=X; mesh.Y=Y; mesh.Z=Z;
        end
 
        function [mesh, inc, scat] = evaluateVolume(obj, args)
            % Evaluate the total cell volume using a grid spacing of dh.
            % NOTE: This assumes the cell is of unit width [-0.5, 0.5]
            arguments; obj; args.dh=0.05; end
            tic; fprintf("Evaluating volume for dh=" + args.dh + "... ");

            % Produce a total volume within the cell with dh separation
            xyts= linspace(-0.5, 0.5, 1/args.dh+1);
            zts = linspace(obj.top, obj.bottom, (obj.top-obj.bottom)/args.dh);
            [xpts,ypts,zpts] = meshgrid(xyts,xyts,zts);

            % Evalute the scattering and incidence fields
            [inc, scat] = obj.evaluateAt([xpts(:) ypts(:) zpts(:)]);
            inc  = reshape(inc, width(xyts), width(xyts), width(zts), []);
            scat = reshape(scat, width(xyts), width(xyts), width(zts), []);
            mesh.X=xpts; mesh.Y=ypts; mesh.Z=zpts;

            % Print
            fprintf("done in " + toc + "s\n");
        end

        function [div, scat] = divergenceAt(obj, points, args)
            % Calculate the 3D divergence at each point by creating a
            % 3D volume around the points using dh separation.
            % Note 1: This will evaluate a 6-point stencil for each point to
            % calculate the central differences.
            % Note 2: The step size can be optimized to find the most exact
            % divergence, but a reasonable step size for central
            % differences is given.
            arguments; obj; points; args.dh=1e-4; end

            div  = zeros(height(points),1);
            scat = zeros(height(points),3);
            for i=1:height(points)
                x0=points(i,1); y0=points(i,2); z0=points(i,3);

                % Evaluate neighbors
                [~,scatxn] = obj.evaluateAt([x0-args.dh, y0, z0]);
                [~,scatxp] = obj.evaluateAt([x0+args.dh, y0, z0]);
                [~,scatyn] = obj.evaluateAt([x0, y0-args.dh, z0]);
                [~,scatyp] = obj.evaluateAt([x0, y0+args.dh, z0]);
                [~,scatzn] = obj.evaluateAt([x0, y0, z0-args.dh]);
                [~,scatzp] = obj.evaluateAt([x0, y0, z0+args.dh]);

                % Calculate central differences
                scatdx = (scatxp(1)-scatxn(1))/(2*args.dh); 
                scatdy = (scatyp(2)-scatyn(2))/(2*args.dh); 
                scatdz = (scatzp(3)-scatzn(3))/(2*args.dh); 
                
                % Return divergence and scattering field for central point
                div(i) = scatdx + scatdy + scatdz;
                scat(i,:) = obj.evaluateAt([x0, y0, z0]);
            end
        end

        function reldiv = getDivergence(obj, args)
            % Calculate relative divergence using random sampling of 
            % points interior to the media domain
            arguments; obj; args.npts=100; args.offset=0.05; args.dh=1e-4; end
            tic; fprintf("Calculating divergence sampling npts=" + args.npts + "... ");

            % Generate random interior sample points
            ns = 0;
            points = zeros(args.npts, 3);
            
            while ns < args.npts
                % Random sample in unit cell offset away from boundaries
                x = (-0.5+args.offset) + (1-2*args.offset)*rand();
                y = (-0.5+args.offset) + (1-2*args.offset)*rand();
                z = (obj.bottom+args.offset) + (obj.height-2*args.offset)*rand();
                interior = true;
                
                % Include the sample if it is away from all interfaces
                for s=1:obj.nsurf
                    fz = obj.surfaces{s}.intf.fz(x, y);
                    if abs(z-fz) <= args.offset; interior=false; break; end
                end
                if interior; ns = ns+1; points(ns, :)=[x,y,z]; end
            end
            
            % Evaluate divergence and field at sample points
            [div, scat] = obj.divergenceAt(points, dh=args.dh);
            
            % Compute relative divergence: ||div E||_L2 / ||E||_L2
            div_norm   = sqrt(sum(abs(div).^2));
            field_norm = sqrt(sum(abs(scat(:)).^2));
            reldiv     = div_norm/field_norm;

            % Print
            fprintf("done in " + toc + "s\n");
        end

        function incident = getIncidentPower(obj)
            % Shorthand helper function to call the waveform method
            incident = obj.waveform.incidentPower();
        end

        function [alphaR, alphaL, alphaF, alphaB] = getPhaseOffsets(obj, n)
            % Shorthand helper function to call the waveform.phaseAt method
            % and retrieve the phase offsets for each neighboring cell
            alphaR = obj.waveform.phaseAt(-2, n);
            alphaL = obj.waveform.phaseAt( 1, n);
            alphaF = obj.waveform.phaseAt( n,-2);
            alphaB = obj.waveform.phaseAt( n, 1);
        end

        function total = getTotalMemSize(obj)
            if isempty(obj.Amat{1,1}); error('A matrix has not been filled.'); end
            if isempty(obj.Bmat{1,1}); error('B matrix has not been filled.'); end
            if isempty(obj.Pmat{1,1}); error('P matrix has not been filled.'); end
            if isempty(obj.Qmat{1,1}); error('Q matrix has not been filled.'); end
            if isempty(obj.Zmat{1,1}); error('Z matrix has not been filled.'); end
            if isempty(obj.Vmat{1,1}); error('V matrix has not been filled.'); end
            if isempty(obj.Wmat{1,1}); error('W matrix has not been filled.'); end
            
            % Calculate the total memory size
            total = cellMBytes(obj.Amat) + ...
                    cellMBytes(obj.Bmat) + ...
                    cellMBytes(obj.Pmat) + ...
                    cellMBytes(obj.Qmat) + ...
                    cellMBytes(obj.Zmat) + ...
                    cellMBytes(obj.Vmat) + ...
                    cellMBytes(obj.Wmat);
        end
    end
end


