classdef MFScell < handle
    %MFScell Containerized representation of cell definition
    %   Holds all interface and media information and is used to generate
    %     the discretization points for surfaces, cell boxes, artificial
    %     radiation surfaces, proxy sources, and surface sources.
    %   Computes the matrixes that satisfy the general solution
    %
    %       [ A  B  0 ]   [ f ]
    %       [ C  Q  0 ] = [ 0 ]
    %       [ Z  V  W ]   [ 0 ]
    %
    %   Where the following conditions are satisfied
    %     1) Dirichlet boundary conditions
    %         Ac + Bd      = f
    %     2) Quasi-periodicity conditions
    %         Cc + Qd      = 0
    %     3) Radiation conditions
    %         Zc + Vd - Wa = 0
    %
    %  For c, d, a coefficients minimizing the conditions.

    properties
        media      % cellarray holding Medium objects
        interfaces % cellarray holding Interface objects
        width      % width of the cell in the x- and y-directions
        dirichlet  % dirichlet boundary condition (PEC/transmission)
        nlayer     % Number of layers in the MFS cell
        nsurf      % Number of interfaces in the MFS cell
        nrads      % Number of radiation surfaces (PEC/transmission)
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
        Cmat       % Interactions between box points and source points
        Qmat       % Interactions between box points and proxy points
        Zmat       % Interactions between radiation points and source points
        Vmat       % Interactions between radiation points and proxy points
        Wmat       % Scattering Bragg modes from radiation points
        coefs      % struct holding MFS solution coefficients
        vol        % Struct holding volumetric field information
    end

    properties (Dependent)
        top        % z-value for the top of the entire cell
        bottom     % z-value for the bottom of the entire cell
        height     % height of entire cell (top-bottom)
        centers    % z-values for the center of each media
    end
    
    methods
        function obj = MFScell(layout, args)
            arguments; layout; args.width=1; args.dirichlet=false; end

            % Validate the input
            if ~isa(layout, 'cell'); error("layout must be a cellarray."); end
            if ~(args.width>0); error("MFS cell width must be larger than 0."); end
            obj.interfaces = layout(1:2:end);
            obj.media      = layout(2:2:end);
            obj.nlayer     = size(obj.media,2);
            obj.nsurf      = size(obj.interfaces,2)-2;
            obj.width      = args.width;
            obj.dirichlet  = args.dirichlet;
            obj.nrads      = 2; % TODO: Update this appropriately

            if ~all(cellfun(@(x) isa(x, 'Medium'), obj.media))
                error('media cellarray contains non-Medium objects.');
            end
            if ~all(cellfun(@(x) isa(x, 'Interface'), obj.interfaces))
                error('interface cellarray contains non-Interface objects.');
            end
            if obj.nsurf < 1
                error('MFScell requires a ceiling, floor, and at least one Interface.');
            end
            if obj.nsurf ~= obj.nlayer-1
                error('Insufficient media for number of Interfaces.');
            end
            if ~issorted(cellfun(@(x) x.zpos, obj.interfaces), 'strictdescend')
                error('MFScell ceiling, floor, and interfaces are not vertically separable.');
            end

            fprintf("Dirichlet: " + obj.dirichlet + "\n");
            fprintf("Ceiling: [zpos=" + obj.interfaces{1}.zpos +"]\n");
            fprintf("Floor:   [zpos=" + obj.interfaces{end}.zpos +"]\n");
            fprintf("Cell Width: " + obj.width + "\n");
            for i=1:obj.nsurf
                fprintf("Interface " + i + ": [zpos=" + obj.interfaces{1+i}.zpos + ...
                                             " fdef=" + obj.interfaces{1+i}.text + "]\n");
            end
            for j=1:obj.nlayer
                fprintf("Medium " + j + ": [eps=" + obj.media{j}.eps + ...
                                         ", mu=" + obj.media{j}.mu + "]\n");
            end

            % Update nlayer to reflect the dirichlet condition
            if obj.dirichlet
                obj.nlayer = obj.nsurf;
                obj.nrads  = 1;
                fprintf("Note: The last medium and radiation floor will be excluded due to dirichlet conditions.\n");
            end

            % Initialize cellarrays
            obj.surfaces = cell(1,obj.nsurf);
            obj.boxes    = cell(1,obj.nlayer);
            obj.proxies  = cell(1,obj.nlayer);
            obj.sources  = cell(1,obj.nsurf);

            % Initialize solution matrices
            obj.Amat = cell(obj.nsurf,  obj.nlayer);
            obj.Bmat = cell(obj.nsurf,  obj.nlayer);
            obj.Cmat = cell(obj.nlayer, obj.nlayer);
            obj.Qmat = cell(obj.nlayer, obj.nlayer);
            obj.Zmat = cell(obj.nrads,  obj.nlayer);
            obj.Vmat = cell(obj.nrads,  obj.nlayer);
            obj.Wmat = cell(obj.nrads,  obj.nrads);

            % Initialize coefficients
            obj.coefs = struct();
            obj.coefs.tau   = cell(obj.nsurf, 1);
            obj.coefs.sigma = cell(obj.nsurf, 1);
            obj.coefs.rho   = cell(obj.nlayer,1);
            obj.coefs.xi    = cell(obj.nlayer,1);
            obj.coefs.alpha = [];
            obj.coefs.beta  = [];

            % Initialize volume data
            obj.vol = struct();
        end

        function top = get.top(obj)
            top = obj.interfaces{1}.zpos;
        end

        function bottom = get.bottom(obj)
            bottom = obj.interfaces{end}.zpos;
        end

        function height = get.height(obj)
            height = obj.top - obj.bottom;
        end

        function centers = get.centers(obj)
            if isempty(obj.proxies); error("Can't get centers: no Proxies."); end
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

        function buildSurfaces(obj, args)
            arguments; obj; args.npts=20; end
            fprintf("Interface targets: [npts=" + args.npts + "]\n");
            obj.nsrfpts = args.npts;
            for i=1:obj.nsurf
                obj.surfaces{i} = Surface(obj.interfaces{i+1}, npts=args.npts);
            end
        end

        function buildSources(obj, args)
            arguments; obj; args.npts=18; args.offset=0.05; args.outward=false; end
            fprintf("Interface sources: [npts=" + args.npts + ...
                    ", offset=" + args.offset + ...
                    ", outward=" + args.outward + "]\n");
            obj.nsrcpts = args.npts;
            for i=1:obj.nsurf
                obj.sources{i} = Source(obj.interfaces{i+1}, npts=args.npts, ...
                                        offset=args.offset, outward=args.outward);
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
            arguments; obj; args.npts=20; args.radius=1.5; args.fib=true; end
            fprintf("Proxy sources: [npts=" + args.npts + ...
                    ", radius=" + args.radius + ", fib=" + args.fib +"]\n");
            obj.nprxpts = args.npts;
            for i=1:obj.nlayer
                zpos = (obj.interfaces{i}.zpos+obj.interfaces{i+1}.zpos)/2;
                obj.proxies{i} = Proxy(npts=args.npts, radius=args.radius, fib=args.fib, zpos=zpos);
            end
        end

        function buildRadSurfs(obj, args)
            arguments; obj; args.npts=20; args.cheby=false; end
            fprintf("Radiation targets: [npts=" + args.npts + ...
                    ", cheby=" + args.cheby + "]\n");
            obj.nradpts = args.npts;
            obj.ceiling = Radsurf(obj.interfaces{1}, npts=args.npts, cheby=args.cheby, upward=true);
            obj.floor   = Radsurf(obj.interfaces{end}, npts=args.npts, cheby=args.cheby);
        end

        function draw(obj, args)
            arguments
                obj;
                args.surfaces=true;
                args.sources=true;
                args.boxes=true;
                args.radsurfs=true;
                args.proxies=true;
                args.wavevectors=true;
                args.normals=false;
            end

            figure
            hold on

            % Surfaces
            for i=1:obj.nsurf
                if args.surfaces; obj.surfaces{i}.draw(); end
                if args.sources; obj.sources{i}.draw(U=~(obj.dirichlet && i==obj.nsurf)); end
            end

            % Boxes and proxies
            for i=1:obj.nlayer
                if args.boxes; obj.boxes{i}.draw(R=false, B=false); end
                if args.proxies; obj.proxies{i}.draw(); end
            end

            % Radiation surfaces
            if args.radsurfs; obj.ceiling.draw(normals=args.normals); end
            if args.radsurfs && ~obj.dirichlet; obj.floor.draw(normals=args.normals); end

            % Wavevectors
            if args.wavevectors
                obj.waveform.draw(tail=obj.interfaces{1}.zpos+1);
            end
            
            % Adjust the plot
            xlabel('x')
            ylabel('y')
            zlabel('z')
            axis equal
            axis xy
            axis tight
            view(45, 45)
        end

        function computeAmatrix(obj)
            tic; fprintf("Computing A matrix... ");
            wfm=obj.waveform; srf=obj.surfaces; src=obj.sources;

            % Prefill
            for s=1:obj.nsurf
                for l=[1 obj.nlayer]; obj.Amat{s,l} = zeros(4*srf{s}.npts^2, 2*src{s}.npts^2); end
                for l=2:min(obj.nlayer,obj.nsurf); obj.Amat{s,l} = zeros(4*srf{s}.npts^2, 4*src{s}.npts^2); end
            end

            % Compute
            for s=1:obj.nsurf
                tt = permute(repmat(srf{s}.tau,   1, 1, src{s}.npts^2), [1,3,2]);
                ss = permute(repmat(srf{s}.sigma, 1, 1, src{s}.npts^2), [1,3,2]);
                for l=s:min(s+1,obj.nlayer) % Consider the dirichlet condition
                    for i=-1:1
                        for j=-1:1

                            % Source points from upper interface
                            AU = [];
                            if l ~= 1 % First layer has no upper interface
                                pts = src{l-1}.U.pts + [i j 0]; % Points as a copy of the shifted cell
                                tGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l-1}.U.tau);
                                sGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l-1}.U.sigma);
                                tGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l-1}.U.tau);
                                sGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l-1}.U.sigma);
                                AU  = [dot(tt,tGE,3) dot(tt,sGE,3); 
                                       dot(ss,tGE,3) dot(ss,sGE,3);
                                       dot(tt,tGH,3) dot(tt,sGH,3); 
                                       dot(ss,tGH,3) dot(ss,sGH,3)];
                            end
    
                            % Source points from lower interface
                            AD = [];
                            if l ~= obj.nsurf+1 % Last layer has no lower interface (transmission only)
                                pts = src{l}.D.pts + [i j 0]; % Points as a copy of the shifted cell
                                tGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l}.D.tau);
                                sGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l}.D.sigma);
                                tGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l}.D.tau);
                                sGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l}.D.sigma);
                                AD  = [dot(tt,tGE,3) dot(tt,sGE,3); 
                                       dot(ss,tGE,3) dot(ss,sGE,3);
                                       dot(tt,tGH,3) dot(tt,sGH,3); 
                                       dot(ss,tGH,3) dot(ss,sGH,3)];
                            end

                            % Neighbor cell contribution to matrix
                            Aij = (wfm.phase(1)^i)*(wfm.phase(2)^j)*[AU AD];
                            obj.Amat{s,l} = obj.Amat{s,l} + Aij;
                        end
                    end
                end 

                % Satisfy the transmission condition n x E1 = - n x E2
                if l==s+1; obj.Amat{s,l} = -obj.Amat{s,l}; end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeBmatrix(obj)
            tic; fprintf("Computing B matrix... ");
            wfm=obj.waveform; srf=obj.surfaces; prx=obj.proxies;
      
            % Compute
            for s=1:obj.nsurf
                tt = permute(repmat(srf{s}.tau,   1, 1, prx{s}.npts^2), [1,3,2]);
                ss = permute(repmat(srf{s}.sigma, 1, 1, prx{s}.npts^2), [1,3,2]);
                for l=s:min(s+1,obj.nlayer) % Consider the dirichlet condition
                    
                    rGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, prx{l}.pts, prx{l}.rho);
                    xGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, prx{l}.pts, prx{l}.xi);
                    rGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, prx{l}.pts, prx{l}.rho);
                    xGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, prx{l}.pts, prx{l}.xi);

                    % Update the submatrix
                    obj.Bmat{s,l}  = [dot(tt,rGE,3) dot(tt,xGE,3);
                                      dot(ss,rGE,3) dot(ss,xGE,3);
                                      dot(tt,rGH,3) dot(tt,xGH,3);
                                      dot(ss,rGH,3) dot(ss,xGH,3)];
                end

                % Satisfy the transmission condition n x E1 = - n x E2
                if l==s+1; obj.Bmat{s,l} = -obj.Bmat{s,l}; end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeCmatrix(obj)
            tic; fprintf("Computing C matrix... ");
            wfm=obj.waveform; box=obj.boxes; src=obj.sources; 
        
            % Define scalar and shift functions for neighboring cells
            alphaR = @(n) wfm.phase(1)^(-2)*wfm.phase(2)^n;
            alphaL = @(n) wfm.phase(1)^( 1)*wfm.phase(2)^n;
            alphaF = @(n) wfm.phase(2)^(-2)*wfm.phase(1)^n;
            alphaB = @(n) wfm.phase(2)^( 1)*wfm.phase(1)^n;
            shiftR = @(n) [ 1  n 0];
            shiftL = @(n) [-1  n 0];
            shiftF = @(n) [ n  1 0];
            shiftB = @(n) [ n -1 0];

            % Prefill
            for l=[1 obj.nlayer]; obj.Cmat{l,l} = zeros(24*box{l}.npts^2, 2*src{1}.npts^2); end
            for l=2:min(obj.nsurf,obj.nlayer); obj.Cmat{l,l} = zeros(24*box{l}.npts^2, 4*src{l}.npts^2); end

            % Compute
            for l=1:obj.nlayer
                for n=-1:1
                    aR=alphaR(n); aL=alphaL(n); aF=alphaF(n); aB=alphaB(n);
                
                    % Source points from upper interface
                    CU = [];
                    if l ~= 1 % First layer has no upper interface
                        ptsR = src{l-1}.U.pts + shiftR(n);
                        ptsL = src{l-1}.U.pts + shiftL(n);
                        ptsF = src{l-1}.U.pts + shiftF(n);
                        ptsB = src{l-1}.U.pts + shiftB(n);

                        % Electric components for upper source points
                        [E1R,NE1R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.tau,   box{l}.R.normal);
                        [E2R,NE2R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.sigma, box{l}.R.normal);
                        [E1L,NE1L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.tau,   box{l}.L.normal);
                        [E2L,NE2L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.sigma, box{l}.L.normal);
                        [E1F,NE1F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.tau,   box{l}.F.normal);
                        [E2F,NE2F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.sigma, box{l}.F.normal);
                        [E1B,NE1B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.tau,   box{l}.B.normal);
                        [E2B,NE2B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.sigma, box{l}.B.normal);

                        % Magnetic components for upper source points
                        [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.tau,   box{l}.R.normal);
                        [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.sigma, box{l}.R.normal);
                        [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.tau,   box{l}.L.normal);
                        [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.sigma, box{l}.L.normal);
                        [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.tau,   box{l}.F.normal);
                        [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.sigma, box{l}.F.normal);
                        [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.tau,   box{l}.B.normal);
                        [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.sigma, box{l}.B.normal);

                        % Left-half of submatrix (influence of MFS subsurface above)
                        CU = [aR*E1R  - aL*E1L  aR*E2R  - aL*E2L;
                              aR*NE1R - aL*NE1L aR*NE2R - aL*NE2L;
                              aF*E1F  - aB*E1B  aF*E2F  - aB*E2B;
                              aF*NE1F - aB*NE1B aF*NE2F - aB*NE2B;
                              aR*H1R  - aL*H1L  aR*H2R  - aL*H2L;
                              aR*NH1R - aL*NH1L aR*NH2R - aL*NH2L;
                              aF*H1F  - aB*H1B  aF*H2F  - aB*H2B;
                              aF*NH1F - aB*NH1B aF*NH2F - aB*NH2B];
                    end

                    % Source points from lower interface
                    CD = [];
                    if l ~= obj.nsurf+1 % Last layer has no lower interface (transmission only)
                        ptsR = src{l}.D.pts + shiftR(n);
                        ptsL = src{l}.D.pts + shiftL(n);
                        ptsF = src{l}.D.pts + shiftF(n);
                        ptsB = src{l}.D.pts + shiftB(n);
                        
                        % Electric components for lower source points
                        [E1R,NE1R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.tau,   box{l}.R.normal);
                        [E2R,NE2R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.sigma, box{l}.R.normal);
                        [E1L,NE1L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.tau,   box{l}.L.normal);
                        [E2L,NE2L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.sigma, box{l}.L.normal);
                        [E1F,NE1F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.tau,   box{l}.F.normal);
                        [E2F,NE2F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.sigma, box{l}.F.normal);
                        [E1B,NE1B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.tau,   box{l}.B.normal);
                        [E2B,NE2B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.sigma, box{l}.B.normal);

                        % Magnetic components for lower source points
                        [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.tau,   box{l}.R.normal);
                        [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.sigma, box{l}.R.normal);
                        [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.tau,   box{l}.L.normal);
                        [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.sigma, box{l}.L.normal);
                        [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.tau,   box{l}.F.normal);
                        [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.sigma, box{l}.F.normal);
                        [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.tau,   box{l}.B.normal);
                        [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.sigma, box{l}.B.normal);

                        % Right-half of submatrix (influence of MFS subsurface below)
                        CD = [aR*E1R  - aL*E1L  aR*E2R  - aL*E2L;
                              aR*NE1R - aL*NE1L aR*NE2R - aL*NE2L;
                              aF*E1F  - aB*E1B  aF*E2F  - aB*E2B;
                              aF*NE1F - aB*NE1B aF*NE2F - aB*NE2B;
                              aR*H1R  - aL*H1L  aR*H2R  - aL*H2L;
                              aR*NH1R - aL*NH1L aR*NH2R - aL*NH2L;
                              aF*H1F  - aB*H1B  aF*H2F  - aB*H2B;
                              aF*NH1F - aB*NH1B aF*NH2F - aB*NH2B];
                    end
                    
                    % Update the submatrix
                    obj.Cmat{l,l} = obj.Cmat{l,l} + [CD CU];
                end
            end           
            fprintf("filled in " + toc + "s\n");
        end

        function computeQmatrix(obj)
            tic; fprintf("Computing Q matrix... ");
            wfm=obj.waveform; box=obj.boxes; prx=obj.proxies; 
        
            % Define phase scalars
            aR=wfm.phase(1)^(-1); aF=wfm.phase(2)^(-1);

            % Compute
            for l=1:obj.nlayer

                % Electric components for proxy points
                [E1R,NE1R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.rho, box{l}.R.normal);
                [E2R,NE2R] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.xi,  box{l}.R.normal);
                [E1L,NE1L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.rho, box{l}.L.normal);
                [E2L,NE2L] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.xi,  box{l}.L.normal);
                [E1F,NE1F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.rho, box{l}.F.normal);
                [E2F,NE2F] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.xi,  box{l}.F.normal);
                [E1B,NE1B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.rho, box{l}.B.normal);
                [E2B,NE2B] = dGnE(wfm.k(l), wfm.omega, wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.xi,  box{l}.B.normal);

                % Magnetic components for proxy points
                [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.rho, box{l}.R.normal);
                [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.xi,  box{l}.R.normal);
                [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.rho, box{l}.L.normal);
                [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.xi,  box{l}.L.normal);
                [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.rho, box{l}.F.normal);
                [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.xi,  box{l}.F.normal);
                [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.rho, box{l}.B.normal);
                [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.xi,  box{l}.B.normal);

                % Update the submatrix
                obj.Qmat{l,l} = [aR*E1R  - E1L  aR*E2R  - E2L;
                                 aR*NE1R - NE1L aR*NE2R - NE2L;
                                 aF*E1F  - E1B  aF*E2F  - E2B;
                                 aF*NE1F - NE1B aF*NE2F - NE2B;
                                 aR*H1R  - H1L  aR*H2R  - H2L;
                                 aR*NH1R - NH1L aR*NH2R - NH2L;
                                 aF*H1F  - H1B  aF*H2F  - H2B;
                                 aF*NH1F - NH1B aF*NH2F - NH2B];
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeZmatrix(obj)
            tic; fprintf("Computing Z matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor; src=obj.sources;

            % Compute upper radiation surface
            obj.Zmat{1,1} = zeros(6*radU.npts^2, 2*src{1}.npts^2);
            for i=-1:1
                for j=-1:1
                    phase = (wfm.phase(1)^i)*(wfm.phase(2)^j);
                    pts = src{1}.D.pts + [i j 0]; % Points as a copy of the shifted cell
                    [E1, NE1] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, pts, src{1}.D.tau,   radU.normal);
                    [E2, NE2] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, pts, src{1}.D.sigma, radU.normal);
                    obj.Zmat{1,1} = obj.Zmat{1,1} ...
                                  + phase*[  E1,   E2;
                                            NE1,  NE2];
                end
            end
            
            % Compute lower radiation surface (if dirichlet=false)
            if ~obj.dirichlet
                obj.Zmat{2,end} = zeros(6*radD.npts^2, 2*src{end}.npts^2);
                for i=-1:1
                    for j=-1:1
                        phase = (wfm.phase(1)^i)*(wfm.phase(2)^j);
                        pts = src{end}.U.pts + [i j 0]; % Points as a copy of the shifted cell
                        [E1, NE1] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, pts, src{end}.U.tau,   radD.normal);
                        [E2, NE2] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, pts, src{end}.U.sigma, radD.normal);
                        obj.Zmat{end,end} = obj.Zmat{end,end} ...
                                          + phase*[  E1,   E2;
                                                    -NE1,  -NE2];
                    end
                end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeVmatrix(obj)
            tic; fprintf("Computing V matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor; prx=obj.proxies;

            % Computer upper radiation surface
            [E1, NE1] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, prx{1}.pts, prx{1}.rho, radU.normal);
            [E2, NE2] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, prx{1}.pts, prx{1}.xi,  radU.normal);
            obj.Vmat{1,1} = [ E1,  E2;
                             NE1, NE2];
                    
            % Compute lower radiation surface (if dirichlet=false)
            if ~obj.dirichlet
                [E1, NE1] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, prx{end}.pts, prx{end}.rho, radD.normal);
                [E2, NE2] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, prx{end}.pts, prx{end}.xi,  radD.normal);
                obj.Vmat{end,end} = [ E1,  E2;
                                     -NE1, -NE2];
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeWmatrix(obj, args)
            arguments; obj; args.bragg=10; end
            tic; fprintf("Computing W matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor;

            % Compute upper radiation surface
            %if obj.dirichlet; ndir=1; else; ndir=-1; end
            [R,nR]        = Rayleigh(wfm.k(1), wfm.U, radU.pts, args.bragg);
            obj.Wmat{1,1} = [-blkdiag( R,  R,  R); 
                             -blkdiag(nR, nR, nR)];

            % Compute lower radiation surface (if dirichlet=false)
            if ~obj.dirichlet
                [R,nR]        = Rayleigh(wfm.k(end), wfm.U, radD.pts, args.bragg);
                obj.Wmat{2,2} = [-blkdiag( R,  R,  R); 
                                  blkdiag(nR, nR, nR)];
            end
            fprintf("filled in " + toc + "s (" + args.bragg + " Bragg modes)\n");
        end

        function solve(obj)
            if isempty(obj.Amat{1,1}); error('A matrix has not been filled.'); end
            if isempty(obj.Bmat{1,1}); error('B matrix has not been filled.'); end
            if isempty(obj.Cmat{1,1}); error('C matrix has not been filled.'); end
            if isempty(obj.Qmat{1,1}); error('Q matrix has not been filled.'); end
            if isempty(obj.Zmat{1,1}); error('Z matrix has not been filled.'); end
            if isempty(obj.Vmat{1,1}); error('V matrix has not been filled.'); end
            if isempty(obj.Wmat{1,1}); error('W matrix has not been filled.'); end
            tic; fprintf("Computing Schur complements... ")
            
            % Create proxy matrices to compute Schur complements onto
            ZERO1 = zeros(size(obj.Amat{1,1},1), size(obj.Wmat{1,1},2));
            ZERO2 = zeros(size(obj.Cmat{1,1},1), size(obj.Wmat{1,1},2));

            % Row/Column swap to squeeze Z,V,W into B,C,Q.
            obj.Bmat{1,1}     = [obj.Bmat{1,1} ZERO1];
            obj.Cmat{1,1}     = [obj.Cmat{1,1}; obj.Zmat{1,1}];
            obj.Qmat{1,1}     = [obj.Qmat{1,1} ZERO2;
                                 obj.Vmat{1,1} obj.Wmat{1,1}];
            if ~obj.dirichlet
                obj.Bmat{end,end} = [obj.Bmat{end,end} ZERO1];
                obj.Cmat{end,end} = [obj.Cmat{end,end}; obj.Zmat{end,end}];
                obj.Qmat{end,end} = [obj.Qmat{end,end} ZERO2;
                                     obj.Vmat{end,end} obj.Wmat{end,end}];
            end
            clear ZERO1 ZERO2

            % Calculate pseudoinverses and Schur complement
            QC=cell(obj.nlayer,1);
            for l=1:height(QC); QC{l}=lsqminnorm(obj.Qmat{l,l},obj.Cmat{l,l}); end
            fprintf("Backsolved in " + toc + "s... "); tic;
            for s=1:obj.nsurf; for l=s:min(s+1,obj.nlayer); obj.Amat{s,l}=obj.Amat{s,l}-obj.Bmat{s,l}*QC{l}; end; end
            fprintf("Fit in " + toc + "s\n"); 

            % Backslash solve with incident wave
            tic; fprintf("Computing MFS coefficients... ");
            inc  = exp(1i*obj.surfaces{1}.pts*obj.waveform.U');
            f    = [-(obj.surfaces{1}.tau  *obj.waveform.E').*inc;
                    -(obj.surfaces{1}.sigma*obj.waveform.E').*inc;
                    -(obj.surfaces{1}.tau  *obj.waveform.M').*inc;
                    -(obj.surfaces{1}.sigma*obj.waveform.M').*inc;
                     zeros(4*(obj.nsurf-1)*obj.surfaces{1}.npts^2,1)];
            soln = lsqminnorm(cell2mat(obj.Amat),f);

            %tau and sigma coefficients (sources)
            c = reshape(soln, obj.sources{1}.npts^2, []);
            for s=1:obj.nsurf
                obj.coefs.tau{s}.D   = c(:,4*(s-1)+1);
                obj.coefs.sigma{s}.D = c(:,4*(s-1)+2);
                obj.coefs.tau{s}.U   = zeros(size(obj.coefs.tau{s}.D));
                obj.coefs.sigma{s}.U = zeros(size(obj.coefs.sigma{s}.D));
                if ~obj.dirichlet || s~=obj.nsurf % Observing dirichlet condition
                    obj.coefs.tau{s}.U   = c(:,4*(s-1)+3);
                    obj.coefs.sigma{s}.U = c(:,4*(s-1)+4);
                end
            end

            % rho and xi coefficients (proxies) 
            c = reshape(soln, 2*obj.sources{1}.npts^2, []);
            QC{1} = -QC{1}*c(:,1);
            for l=2:obj.nsurf; QC{l}=-QC{l}*[c(:,2*(l-1));c(:,2*(l-1)+1)]; end
            if ~obj.dirichlet; QC{end} = -QC{end}*c(:,2*obj.nlayer-2); end
            for l=1:obj.nlayer
                npts = obj.proxies{l}.npts^2;
                obj.coefs.rho{l} = QC{l}(1:npts);
                obj.coefs.xi{l}  = QC{l}(npts+1:2*npts);
            end

            % alpha and beta coefficients (radiation energy)
            a = QC{1}(2*obj.proxies{1}.npts^2+1:end);
            a = reshape(a,sqrt(height(a)/3),sqrt(height(a)/3),3);
            obj.coefs.alpha = squeeze(num2cell(a,[1 2]));
            obj.coefs.beta = cellfun(@(x) zeros(size(obj.coefs.alpha{1,1})), ...
                obj.coefs.alpha, 'UniformOutput', false);
            if ~obj.dirichlet % No radiation floor with dirichlet condition
                b = QC{end}(2*obj.proxies{end}.npts^2+1:end);
                b = reshape(b,sqrt(height(b)/3),sqrt(height(b)/3),3);
                obj.coefs.beta = squeeze(num2cell(b,[1 2]));
            end
            fprintf("solved in " + toc + "s\n"); 
        end

        function incident = getIncidentPower(obj)
            incident = obj.waveform.incidentPower();
        end

        function [reflected, transmitted] = getScatteredPower(obj)
            % Calculate the power of the reflected and transmitted
            %   scattering waves outside the cell enclosure
            % Ref: Efficient numerical solution of electromagnetic 
            %      scattering from doubly-periodic arrays of 
            %      axisymmetric objects, pp23 (App.B)
            % NOTE: This function assumes the width of the cell is 
            % of unit dimensions (i.e., period = [1,1])
            wfm=obj.waveform; alpha=obj.coefs.alpha; beta=obj.coefs.beta;

            trunc  = (height(alpha{1})-1)/2;
            period = [1 1];
            one    = ones(size(alpha{1}));
            scalar = (1/2)/(wfm.omega*wfm.mu(1));
            
            % kappa terms
            [k_y_n, k_x_m] = meshgrid(-trunc:trunc, -trunc:trunc);
            k_x_m   = wfm.U(1) + 2*pi*k_x_m/period(1);
            k_y_n   = wfm.U(2) + 2*pi*k_y_n/period(2);

            % reflected wave
            x=alpha{1}; y=alpha{2}; z=alpha{3};
            k_z_mn    = sqrt(wfm.k(1)^2*one - k_x_m.^2 - k_y_n.^2);
            power     = x.*(k_z_mn.*conj(x) - k_x_m.*conj(z)) ...
                      - y.*(k_y_n.*conj(z) - k_z_mn.*conj(y));
            reflected = scalar*real(sum(sum(power)));

            % transmitted wave
            x=beta{1}; y=beta{2}; z=beta{3};
            k_z_mn      = sqrt(wfm.k(end)^2*one - k_x_m.^2 - k_y_n.^2);
            power       = x.*(k_z_mn.*conj(x) + k_x_m.*conj(z)) ...
                        + y.*(k_y_n.*conj(z) + k_z_mn.*conj(y));
            transmitted = scalar*real(sum(sum(power)));
        end

        function [inc,scat] = evaluateAt(obj, points)
            x=points(:,1); y=points(:,2); z=points(:,3);
            wfm=obj.waveform; srf=obj.surfaces;
            src=obj.sources; prx=obj.proxies;
        
            % Construct an indexer for which layer each point lies
            in      = cell(obj.nsurf+1, 1);
            in{1}   = find(z >= srf{1}.fz(x,y));
            for l=2:obj.nsurf; in{l} = find(z < srf{l-1}.fz(x,y) & z > srf{l}.fz(x,y)); end
            in{end} = find(z <= srf{end}.fz(x,y));

            % Evaluate the test points
            incident       = exp(1i*points*wfm.U')*wfm.E;
            solns          = zeros(size(points));
            solns(in{1},:) = solns(in{1},:) + incident(in{1},:);
            inc            = solns;

            for l=1:obj.nlayer
                
                % Skip the layer if there are no target points to compute
                if isempty(in{l}); continue; end

                % Upper subsurface source points to target interactions
                if l ~= 1 % First layer has no upper interface
                    for i=-1:1
                        for j=-1:1
                            alpha   = (wfm.phase(1)^i)*(wfm.phase(2)^j);
                            tauGE   = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), src{l-1}.U.pts + [i j 0], src{l-1}.U.tau);
                            sigmaGE = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), src{l-1}.U.pts + [i j 0], src{l-1}.U.sigma);
                            tau     = reshape(squeeze(pagemtimes(tauGE,   obj.coefs.tau{l-1}.U)), [], 3);
                            sigma   = reshape(squeeze(pagemtimes(sigmaGE, obj.coefs.sigma{l-1}.U)), [], 3);
            
                            % Update the solution space
                            solns(in{l},:) = solns(in{l},:) + tau + sigma;
                        end
                    end
                end

                % Lower subsurface source points to target interactions
                if l ~= obj.nsurf+1 % Last layer has no lower interface
                    for i=-1:1
                        for j=-1:1
                            alpha   = (wfm.phase(1)^i)*(wfm.phase(2)^j);
                            tauGE   = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), src{l}.D.pts + [i j 0], src{l}.D.tau);
                            sigmaGE = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), src{l}.D.pts + [i j 0], src{l}.D.sigma);
                            tau     = reshape(squeeze(pagemtimes(tauGE,   obj.coefs.tau{l}.D)), [], 3);
                            sigma   = reshape(squeeze(pagemtimes(sigmaGE, obj.coefs.sigma{l}.D)), [], 3);
            
                            % Update the solution space
                            solns(in{l},:) = solns(in{l},:) + tau + sigma;
                        end
                    end
                end

                % Far-field proxy points to target interactions
                rhoGE = GE(wfm.k(l), wfm.omega, points(in{l},:), prx{l}.pts, prx{l}.rho);
                xiGE  = GE(wfm.k(l), wfm.omega, points(in{l},:), prx{l}.pts, prx{l}.xi);
                rho   = reshape(squeeze(pagemtimes(rhoGE, obj.coefs.rho{l})), [], 3);
                xi    = reshape(squeeze(pagemtimes(xiGE,  obj.coefs.xi{l})), [], 3);
    
                % Update the solution space
                solns(in{l},:) = solns(in{l},:) + rho + xi; 
            end

            scat = solns;
        end

        function calculateVolumeData(obj, args)
            % Calculate volumetric data for divergence and mesh evaluation
            % NOTE: This assumes the cell is of unit width [-0.5,0.5]
            arguments; obj; args.hvol=0.05; end
            tic; fprintf("Calculating volumetric data with hvol=" + args.hvol + "... ");

            % Produce a mesh
            xticks=-0.5-args.hvol:args.hvol:0.5+args.hvol; yticks=xticks;
            zticks=obj.bottom()-args.hvol:args.hvol:obj.top()+args.hvol;
            [xpts, ypts, zpts] = meshgrid(xticks,yticks,zticks);
            targets = [xpts(:) ypts(:) zpts(:)];

            % Set the incident field, scattering field, and divergence field
            [incident, solns] = obj.evaluateAt(targets);
            incident3d = reshape(incident, width(xticks), width(yticks), width(zticks), []);
            scatter3d  = reshape(solns, width(xticks), width(yticks), width(zticks), []);
            diverge3d  = divergence(xticks, yticks, zticks, ...
                scatter3d(:,:,:,1), scatter3d(:,:,:,2), scatter3d(:,:,:,3));

            fprintf("done in " + toc + "s\n");

            % Chop the perimeter of the fields and bounds used in finite difference
            diverge3d  = diverge3d(2:end-1,2:end-1,2:end-1);
            incident3d = incident3d(2:end-1,2:end-1,2:end-1,:);
            scatter3d  = scatter3d(2:end-1,2:end-1,2:end-1,:);
            xpts=xpts(2:end-1,2:end-1,2:end-1);
            ypts=ypts(2:end-1,2:end-1,2:end-1);
            zpts=zpts(2:end-1,2:end-1,2:end-1);
            xticks=xticks(2:end-1); yticks=yticks(2:end-1); zticks=zticks(2:end-1);

            % Assign the incident field
            obj.vol.Ei = struct();
            obj.vol.Ei.x = incident3d(:,:,:,1);
            obj.vol.Ei.y = incident3d(:,:,:,2);
            obj.vol.Ei.z = incident3d(:,:,:,3);

            % Assign the scattering field
            obj.vol.Etot = struct();
            obj.vol.Etot.x = scatter3d(:,:,:,1);
            obj.vol.Etot.y = scatter3d(:,:,:,2);
            obj.vol.Etot.z = scatter3d(:,:,:,3);

            % Assign the divergence field
            obj.vol.divergence = diverge3d;

            % Assign the bounds
            obj.vol.xticks = xticks;
            obj.vol.yticks = yticks;
            obj.vol.zticks = zticks;
            obj.vol.xpts   = xpts;
            obj.vol.ypts   = ypts;
            obj.vol.zpts   = zpts;     
        end

        function divp = divergenceAt(obj, points)
            x=points(:,1); y=points(:,2); z=points(:,3);
            if ~isfield(obj.vol, 'divergence'); error('No divergence field calculated.'); end
            divp = interp3(obj.vol.xticks, obj.vol.yticks, obj.vol.zticks, ...
                obj.vol.divergence, x, y, z, 'linear');
        end
    end
end


