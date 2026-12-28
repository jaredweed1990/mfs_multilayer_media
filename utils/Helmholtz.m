classdef Helmholtz < MFScell
    % MFScell represented as a solution to Helmholtz's Equations
    % Note: Helmholtz Equations only apply to "in-plane" problems.

    methods
        function obj = Helmholtz(layout, args)
            arguments; layout; args.width=1; args.bdist=1; end
            
            % Call parent constructor
            obj = obj@MFScell(layout, 'width', args.width, 'bdist', args.bdist);
            
            % Initialize coefficients
            obj.coefs       = struct();
            obj.coefs.c     = cell(obj.nsurf, 1); 
            obj.coefs.d     = cell(obj.nlayer, 1);
            obj.coefs.alpha = [];
            obj.coefs.beta  = [];
        end
        
        function computeAmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the interface
            tic; fprintf("Computing A matrix... ");
            wfm=obj.waveform; srf=obj.surfaces; src=obj.sources;

            % Prefill
            for s=1:obj.nsurf
                if obj.dirichlet && s==obj.nsurf
                    for l=[1 obj.nlayer]; obj.Amat{s,l} = zeros(obj.nsrfpts^2, obj.nsrcpts^2); end
                    for l=2:obj.nsurf;    obj.Amat{s,l} = zeros(obj.nsrfpts^2, 2*obj.nsrcpts^2); end
                else
                    for l=[1 obj.nlayer]; obj.Amat{s,l} = zeros(2*obj.nsrfpts^2, obj.nsrcpts^2); end
                    for l=2:obj.nsurf;    obj.Amat{s,l} = zeros(2*obj.nsrfpts^2, 2*obj.nsrcpts^2); end
                end
            end

            % Compute
            for s=1:obj.nsurf
                for l=s:min(s+1,obj.nlayer) % Dirichlet condition
                    for i=-1:1
                        for j=-1:1
                            
                            % Source points from outside surface above the layer
                            AU = []; 
                            if l ~= 1 % First layer has no sources above 
                                pts    = src{l-1}.U.pts + [i j 0];
                                [U,NU] = dGn(wfm.k(l), srf{s}.pts, pts, srf{s}.normal);
                                
                                % Last interface depends on dirichlet condition
                                if obj.dirichlet && s==obj.nsurf 
                                    AU = U; 
                                else
                                    AU = [U; NU]; 
                                end
                            end
    
                            % Source points from outside surface below the layer
                            AD = []; 
                            if l ~= obj.nsurf+1 % Last layer has no sources below (if neumann)
                                pts    = src{l}.D.pts + [i j 0];
                                [D,ND] = dGn(wfm.k(l), srf{s}.pts, pts, srf{s}.normal);
                                
                                % Last interface depends on dirichlet condition
                                if obj.dirichlet && s==obj.nsurf
                                    AD = D;
                                else
                                    AD = [D; ND]; 
                                end
                            end

                            % Neighboring cell contributions to matrix
                            Aij = wfm.phaseAt(i,j)*[AU AD];
                            obj.Amat{s,l} = obj.Amat{s,l} + Aij;
                        end
                    end
                end

                % Satisfy transmission condition
                if l~=s; obj.Amat{s,l} = -obj.Amat{s,l}; end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeBmatrix(obj)
            % Compute the influence of far-field source points onto the
            % target points described by the interface
            tic; fprintf("Computing B matrix... ");
            wfm=obj.waveform; srf=obj.surfaces; prx=obj.proxies;
      
            % Compute
            for s=1:obj.nsurf
                for l=s:min(s+1,obj.nlayer)
                    [B,NB] = dGn(wfm.k(l), srf{s}.pts, prx{l}.pts, srf{s}.normal);
                    
                    % Last interface depends on dirichlet condition 
                    if obj.dirichlet && s==obj.nsurf
                        M = B; 
                    else 
                        M = [B; NB];
                    end

                    % Update the submatrix
                    obj.Bmat{s,l} = M;
                end

                % Satisfy the transmission condition
                if l~=s; obj.Bmat{s,l} = -obj.Bmat{s,l}; end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computePmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the cell boundaries (walls)
            tic; fprintf("Computing P matrix... ");
            wfm=obj.waveform; box=obj.boxes; src=obj.sources; 

            % Prefill
            for l=[1 obj.nlayer]; obj.Pmat{l,l} = zeros(4*obj.nboxpts^2, obj.nsrcpts^2); end
            for s=2:obj.nsurf;    obj.Pmat{s,s} = zeros(4*obj.nboxpts^2, 2*obj.nsrcpts^2); end

            % Compute
            for l=1:obj.nlayer
                for n=-1:1
                    % Calculate the face offsets for the current cell
                    [aR,aL,aF,aB] = obj.getPhaseOffsets(n);
                
                    % Source points from outside surface above the layer
                    PU = []; 
                    if l ~= 1 % First layer has no sources above
                        ptsR = src{l-1}.U.pts + [ 1  n 0];
                        ptsL = src{l-1}.U.pts + [-1  n 0];
                        ptsF = src{l-1}.U.pts + [ n  1 0];
                        ptsB = src{l-1}.U.pts + [ n -1 0];

                        % Contributions of all four neighboring directions
                        [R,NR] = dGn(wfm.k(l), box{l}.R.pts, ptsL, box{l}.R.normal);
                        [L,NL] = dGn(wfm.k(l), box{l}.L.pts, ptsR, box{l}.L.normal);
                        [F,NF] = dGn(wfm.k(l), box{l}.F.pts, ptsB, box{l}.F.normal);
                        [B,NB] = dGn(wfm.k(l), box{l}.B.pts, ptsF, box{l}.B.normal);

                        % Left-half of submatrix
                        PU = [aR*R  - aL*L;
                              aR*NR - aL*NL;
                              aF*F  - aB*B;
                              aF*NF - aB*NB];
                    end

                    % Source points from outside surface below the layer
                    PD = [];
                    if l ~= obj.nsurf+1 % Last layer has no sources below (if neumann)
                        ptsR = src{l}.D.pts + [ 1  n 0];
                        ptsL = src{l}.D.pts + [-1  n 0];
                        ptsF = src{l}.D.pts + [ n  1 0];
                        ptsB = src{l}.D.pts + [ n -1 0];
                        
                        % Contributions of all four neighboring directions
                        [R,NR] = dGn(wfm.k(l), box{l}.R.pts, ptsL, box{l}.R.normal);
                        [L,NL] = dGn(wfm.k(l), box{l}.L.pts, ptsR, box{l}.L.normal);
                        [F,NF] = dGn(wfm.k(l), box{l}.F.pts, ptsB, box{l}.F.normal);
                        [B,NB] = dGn(wfm.k(l), box{l}.B.pts, ptsF, box{l}.B.normal);

                        % Right-half of submatrix
                        PD = [aR*R  - aL*L;
                              aR*NR - aL*NL;
                              aF*F  - aB*B;
                              aF*NF - aB*NB];
                    end

                    % Update the submatrix
                    obj.Pmat{l,l} = obj.Pmat{l,l} + [PU PD];
                end
            end           
            fprintf("filled in " + toc + "s\n");
        end

        function computeQmatrix(obj)
            % Compute the influence of far-field source points onto the
            % target points described by the cell boundaries (walls)
            tic; fprintf("Computing Q matrix... ");
            wfm=obj.waveform; box=obj.boxes; prx=obj.proxies; 
        
            % Define phase offset
            aR=wfm.phaseAt(-1,0); aF=wfm.phaseAt(0,-1);

            % Compute
            for l=1:obj.nlayer

                % Contributions of all four neighboring directions
                [R,NR] = dGn(wfm.k(l), box{l}.R.pts, prx{l}.pts, box{l}.R.normal);
                [L,NL] = dGn(wfm.k(l), box{l}.L.pts, prx{l}.pts, box{l}.L.normal);
                [F,NF] = dGn(wfm.k(l), box{l}.F.pts, prx{l}.pts, box{l}.F.normal);
                [B,NB] = dGn(wfm.k(l), box{l}.B.pts, prx{l}.pts, box{l}.B.normal);

                % Update the submatrix
                obj.Qmat{l,l} = [aR*R  - L;
                                 aR*NR - NL;
                                 aF*F  - B;
                                 aF*NF - NB];
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeZmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the radiation surfaces
            tic; fprintf("Computing Z matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor; src=obj.sources;

            % Compute upper radiation surface
            obj.Zmat{1,1} = zeros(2*obj.nradpts^2, obj.nsrcpts^2);
            for i=-1:1
                for j=-1:1
                    phase  = wfm.phaseAt(i,j);
                    srcpts = src{1}.D.pts + [i j 0];
                    [U,NU] = dGn(wfm.k(1), radU.pts, srcpts, radU.normal);
                    obj.Zmat{1,1} = obj.Zmat{1,1} + phase*[U; NU];
                end
            end

            % Compute lower radiation surface (if neumann)
            if ~obj.dirichlet
                obj.Zmat{end,end} = zeros(2*obj.nradpts^2, obj.nsrcpts^2);
                for i=-1:1
                    for j=-1:1
                        phase  = wfm.phaseAt(i,j);
                        srcpts = src{end}.U.pts + [i j 0];
                        [D,ND] = dGn(wfm.k(end), radD.pts, srcpts, radD.normal);
                        obj.Zmat{end,end} = obj.Zmat{end,end} + phase*[D; -ND];
                    end
                end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeVmatrix(obj)
            % Compute the influence of far-field source points onto the
            % target points described by the radiation surfaces
            tic; fprintf("Computing V matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor; prx=obj.proxies;

            % Computer upper radiation surface
            [U,NU] = dGn(wfm.k(1), radU.pts, prx{1}.pts, radU.normal);
            obj.Vmat{1,1} = [U; NU];
                    
            % Compute lower radiation surface (if neumann)
            if ~obj.dirichlet
                [D,ND] = dGn(wfm.k(end), radD.pts, prx{end}.pts, radD.normal);
                obj.Vmat{end,end} = [D; -ND];
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeWmatrix(obj, args)
            % Compute the influence of Rayleigh scattering onto the
            % target points described by the radiation surfaces
            arguments; obj; args.bragg=10; end
            tic; fprintf("Computing W matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor;

            % Compute upper radiation surface
            [R,NR] = Rayleigh(wfm.k(1), wfm.U, radU.pts, args.bragg);
            obj.Wmat{1,1} = [-R; -NR];

            % Compute lower radiation surface (if neumann)
            if ~obj.dirichlet
                [R,NR] = Rayleigh(wfm.k(end), wfm.U, radD.pts, args.bragg);
                obj.Wmat{2,2} = [-R; NR];
            end
            fprintf("filled in " + toc + "s (" + args.bragg + " Bragg modes)\n");
        end

        function f = computeRHS(obj)
            % Form the RHS of the problem
            inc = exp(1i*obj.surfaces{1}.pts*obj.waveform.U');
            f   = -(1).*inc;
            if ~(obj.dirichlet && obj.nsurf==1)
                f = [f; -(1i*obj.surfaces{1}.normal*obj.waveform.U').*inc];
            end
            f = [f; zeros(height(cell2mat(obj.Amat))-height(f),1)];
        end

        function extractCoefs(obj, soln, QP)
            % near-field source coefficients
            c = reshape(soln, obj.nsrcpts^2, []);
            for s=1:obj.nsurf
                obj.coefs.c{s}.D = c(:,2*(s-1)+1);
                obj.coefs.c{s}.U = zeros(size(obj.coefs.c{s}.D));
                if ~(obj.dirichlet && s==obj.nsurf)
                    obj.coefs.c{s}.U = c(:,2*(s-1)+2);
                end
            end

            % far-field proxy coefficients
            c = reshape(soln, obj.nsrcpts^2, []);
            QP{1} = -QP{1}*c(:,1);
            for l=2:obj.nsurf; QP{l}=-QP{l}*[c(:,2*(l-1));c(:,2*(l-1)+1)]; end
            if ~obj.dirichlet; QP{end} = -QP{end}*c(:,2*obj.nlayer-2); end
            for l=1:obj.nlayer
                obj.coefs.d{l} = QP{l}(1:obj.nprxpts^2);
            end

            % alpha and beta radiation coefficients
            a = QP{1}(obj.nprxpts^2+1:end);
            a = reshape(a,sqrt(height(a)),[]);
            obj.coefs.alpha = a;
            obj.coefs.beta  = zeros(size(a));
            if ~obj.dirichlet
                b = QP{end}(obj.nprxpts^2+1:end);
                b = reshape(b,sqrt(height(b)),[]);
                obj.coefs.beta = b;
            end
        end

        function [reflected, transmitted] = getScatteredPower(obj)
            % Calculate the power of the reflected and transmitted
            %   scattering waves outside the cell enclosure
            % NOTE: This function assumes the width of the cell is 
            % of unit dimensions (i.e., period = [1,1])
            wfm=obj.waveform; alpha=obj.coefs.alpha; beta=obj.coefs.beta;
            
            trunc  = (height(alpha)-1)/2;
            period = [1 1];
            one    = ones(size(alpha));
            uscale = (1/2)/(wfm.omega*wfm.mu(1));
            dscale = (1/2)/(wfm.omega*wfm.mu(end));
             
            % kappa terms
            [k_y_n, k_x_m] = meshgrid(-trunc:trunc, -trunc:trunc);
            k_x_m   = wfm.U(1) + 2*pi*k_x_m/period(1);
            k_y_n   = wfm.U(2) + 2*pi*k_y_n/period(2);
            k_zu_mn = sqrt(wfm.k(1)^2*one - k_x_m.^2 - k_y_n.^2);
            k_zd_mn = sqrt(wfm.k(end)^2*one - k_x_m.^2 - k_y_n.^2);

            % reflected wave
            power = k_zu_mn.*abs(alpha).^2;
            reflected = uscale*real(sum(sum(power)));

            % transmitted wave
            power = k_zd_mn.*abs(beta).^2;
            transmitted = dscale*real(sum(sum(power)));
        end

        function [inc,scat] = evaluateAt(obj, points)
            % Evaluate a series of [Nx3] points in the space after
            % the MFScell has been solved for the necessary coefficients.
            % Returns both the incident wave for each point and the
            % scattering solution as [Nx3] matrices. The field can be
            % calculated as inc+scat.
            x=points(:,1); y=points(:,2); z=points(:,3);
            wfm=obj.waveform; srf=obj.surfaces;
            src=obj.sources; prx=obj.proxies;
            offset=@(i) round(i) - sign(i).*(abs(i-fix(i))==0.5);

            % Shift points outside the primary cell into the cell and
            % Calculate the required phase shift
            xoffset = offset(x); 
            yoffset = offset(y);
            poffset = wfm.phaseAt(xoffset, yoffset);
            points  = [x-xoffset y-yoffset z];
        
            % Construct an indexer for which layer each point lies
            in      = cell(obj.nsurf+1, 1);
            in{1}   = find(z > srf{1}.fz(x,y));
            for l=2:obj.nsurf; in{l} = find(z <= srf{l-1}.fz(x,y) & z > srf{l}.fz(x,y)); end
            in{end} = find(z <= srf{end}.fz(x,y));

            % Construct the incident and scatter wave data
            incident = exp(1i*points*wfm.U')*wfm.E;
            scalar   = zeros(size(points,1), 1); 
            inc      = zeros(size(points));
            inc(in{1},:) = incident(in{1},:);

            % Calculate the scattering wave at each point
            for l=1:obj.nlayer
                if isempty(in{l}); continue; end

                % Near field source-to-target interactions
                for i=-1:1
                    for j=-1:1
                        
                        % Upper source points
                        if l ~= 1
                            srcpts = src{l-1}.U.pts + [i j 0];
                            alpha  = wfm.phaseAt(i,j);
                            Ucont  = alpha*G(wfm.k(l), points(in{l},:), srcpts);
                            Ucont  = Ucont*obj.coefs.c{l-1}.U;
                            scalar(in{l}) = scalar(in{l}) + Ucont;
                        end

                        % Lower source points
                        if l ~= obj.nsurf+1
                            srcpts = src{l}.D.pts + [i j 0];
                            alpha  = wfm.phaseAt(i,j);
                            Dcont  = alpha*G(wfm.k(l), points(in{l},:), srcpts);
                            Dcont  = Dcont*obj.coefs.c{l}.D;
                            scalar(in{l}) = scalar(in{l}) + Dcont;
                        end
                    end
                end

                % Far-field proxy-to-target interactions
                Pcont = G(wfm.k(l), points(in{l},:), prx{l}.pts);
                Pcont = Pcont*obj.coefs.d{l};
                scalar(in{l}) = scalar(in{l}) + Pcont;
            end

            % Apply polarization and phase offset
            inc  = poffset.*inc;
            scat = scalar*wfm.E;
            scat = poffset.*scat;
        end
    end
end


