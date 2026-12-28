classdef Maxwell < MFScell
    % MFScell represented as a solution to Maxwell's Equations
    
    methods
        function obj = Maxwell(layout, args)
            arguments; layout; args.width=1; args.bdist=1; end
            
            % Call parent constructor
            obj = obj@MFScell(layout, 'width', args.width, 'bdist', args.bdist);
            
            % Initialize coefficients
            obj.coefs       = struct();
            obj.coefs.tau   = cell(obj.nsurf, 1); 
            obj.coefs.sigma = cell(obj.nsurf, 1);  
            obj.coefs.rho   = cell(obj.nlayer, 1); 
            obj.coefs.xi    = cell(obj.nlayer, 1); 
            obj.coefs.alpha = cell(1,3);
            obj.coefs.beta  = cell(1,3);
        end
        
        function computeAmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the interface
            tic; fprintf("Computing A matrix... ");
            wfm=obj.waveform; srf=obj.surfaces; src=obj.sources;

            % Prefill
            for s=1:obj.nsurf
                if obj.dirichlet && s==obj.nsurf
                    for l=[1 obj.nlayer]; obj.Amat{s,l} = zeros(2*obj.nsrfpts^2, 2*obj.nsrcpts^2); end
                    for l=2:obj.nsurf;    obj.Amat{s,l} = zeros(2*obj.nsrfpts^2, 4*obj.nsrcpts^2); end
                else
                    for l=[1 obj.nlayer]; obj.Amat{s,l} = zeros(4*obj.nsrfpts^2, 2*obj.nsrcpts^2); end
                    for l=2:obj.nsurf;    obj.Amat{s,l} = zeros(4*obj.nsrfpts^2, 4*obj.nsrcpts^2); end
                end
            end

            % Compute
            for s=1:obj.nsurf
                tt = permute(repmat(srf{s}.tau,   1, 1, obj.nsrcpts^2), [1,3,2]);
                ss = permute(repmat(srf{s}.sigma, 1, 1, obj.nsrcpts^2), [1,3,2]);
                for l=s:min(s+1,obj.nlayer)
                    for i=-1:1
                        for j=-1:1

                            % Source points from outside surface above the layer
                            AU = [];
                            if l ~= 1 % First layer has no sources above 
                                pts = src{l-1}.U.pts + [i j 0];
                                tGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l-1}.U.tau);
                                sGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l-1}.U.sigma);
                                AU  = [dot(tt,tGE,3) dot(tt,sGE,3); 
                                       dot(ss,tGE,3) dot(ss,sGE,3)];

                                % Last interface depends on dirichlet condition
                                if ~(obj.dirichlet && s==obj.nsurf)
                                    tGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l-1}.U.tau);
                                    sGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l-1}.U.sigma);
                                    AU  = [AU;
                                           dot(tt,tGH,3) dot(tt,sGH,3); 
                                           dot(ss,tGH,3) dot(ss,sGH,3)];
                                end
                            end
    
                            % Source points from outside surface below the layer
                            AD = [];
                            if l ~= obj.nsurf+1 % Last layer has no sources below (if dielectric)
                                pts = src{l}.D.pts + [i j 0];
                                tGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l}.D.tau);
                                sGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, pts, src{l}.D.sigma);
                                AD  = [dot(tt,tGE,3) dot(tt,sGE,3); 
                                       dot(ss,tGE,3) dot(ss,sGE,3)];

                                % Last interface depends on dirichlet condition
                                if ~(obj.dirichlet && s==obj.nsurf)
                                    tGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l}.D.tau);
                                    sGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, pts, src{l}.D.sigma);
                                    AD  = [AD;
                                           dot(tt,tGH,3) dot(tt,sGH,3); 
                                           dot(ss,tGH,3) dot(ss,sGH,3)];
                                end
                            end

                            % Neighboring cell contributions to matrix
                            Aij = wfm.phaseAt(i,j)*[AU AD];
                            obj.Amat{s,l} = obj.Amat{s,l} + Aij;
                        end
                    end
                    
                    % Satisfy the transmission condition
                    if l~=s; obj.Amat{s,l} = -obj.Amat{s,l}; end
                end 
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
                tt = permute(repmat(srf{s}.tau,   1, 1, prx{s}.npts^2), [1,3,2]);
                ss = permute(repmat(srf{s}.sigma, 1, 1, prx{s}.npts^2), [1,3,2]);
                
                for l=s:min(s+1,obj.nlayer)
                    rGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, prx{l}.pts, prx{l}.rho);
                    xGE = GE(wfm.k(l), wfm.omega, srf{s}.pts, prx{l}.pts, prx{l}.xi);
                    BB  = [dot(tt,rGE,3) dot(tt,xGE,3);
                           dot(ss,rGE,3) dot(ss,xGE,3)];

                    % Last interface depends on dirichlet condition
                    if ~(obj.dirichlet && s==obj.nsurf)
                        rGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, prx{l}.pts, prx{l}.rho);
                        xGH = GH(wfm.k(l), wfm.mu(l), srf{s}.pts, prx{l}.pts, prx{l}.xi);
                        BB  = [BB; 
                               dot(tt,rGH,3) dot(tt,xGH,3);
                               dot(ss,rGH,3) dot(ss,xGH,3)];
                    end

                    % Update the submatrix
                    obj.Bmat{s,l} = BB;
                    
                    % Satisfy the transmission condition
                    if l~=s; obj.Bmat{s,l} = -obj.Bmat{s,l}; end
                end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computePmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the cell boundaries (walls)
            tic; fprintf("Computing P matrix... ");
            wfm=obj.waveform; box=obj.boxes; src=obj.sources;

            % Prefill
            for l=[1 obj.nlayer]; obj.Pmat{l,l} = zeros(12*obj.nboxpts^2, 2*obj.nsrcpts^2); end
            for s=2:obj.nsurf;    obj.Pmat{s,s} = zeros(12*obj.nboxpts^2, 4*obj.nsrcpts^2); end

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
                        % if args.magnetic
                        %     [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.tau,   box{l}.R.normal);
                        %     [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l-1}.U.sigma, box{l}.R.normal);
                        %     [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.tau,   box{l}.L.normal);
                        %     [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l-1}.U.sigma, box{l}.L.normal);
                        %     [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.tau,   box{l}.F.normal);
                        %     [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l-1}.U.sigma, box{l}.F.normal);
                        %     [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.tau,   box{l}.B.normal);
                        %     [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l-1}.U.sigma, box{l}.B.normal);
                        % end

                        % Left-half of submatrix (influence of MFS subsurface above)
                        PU = [aR*E1R  - aL*E1L  aR*E2R  - aL*E2L;
                              aR*NE1R - aL*NE1L aR*NE2R - aL*NE2L;
                              aF*E1F  - aB*E1B  aF*E2F  - aB*E2B;
                              aF*NE1F - aB*NE1B aF*NE2F - aB*NE2B];
                        % if args.magnetic
                        %     PU = [PU;
                        %           aR*H1R  - aL*H1L  aR*H2R  - aL*H2L;
                        %           aR*NH1R - aL*NH1L aR*NH2R - aL*NH2L;
                        %           aF*H1F  - aB*H1B  aF*H2F  - aB*H2B;
                        %           aF*NH1F - aB*NH1B aF*NH2F - aB*NH2B];
                        % end
                    end

                    % Source points from outside surface below the layer
                    PD = [];
                    if l ~= obj.nsurf+1 % Last layer has no sources below (if dielectric)
                        ptsR = src{l}.D.pts + [ 1  n 0];
                        ptsL = src{l}.D.pts + [-1  n 0];
                        ptsF = src{l}.D.pts + [ n  1 0];
                        ptsB = src{l}.D.pts + [ n -1 0];
                        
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
                        % if args.magnetic
                        %     [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.tau,   box{l}.R.normal);
                        %     [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, ptsL, src{l}.D.sigma, box{l}.R.normal);
                        %     [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.tau,   box{l}.L.normal);
                        %     [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, ptsR, src{l}.D.sigma, box{l}.L.normal);
                        %     [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.tau,   box{l}.F.normal);
                        %     [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, ptsB, src{l}.D.sigma, box{l}.F.normal);
                        %     [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.tau,   box{l}.B.normal);
                        %     [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, ptsF, src{l}.D.sigma, box{l}.B.normal);
                        % end

                        % Right-half of submatrix (influence of MFS subsurface below)
                        PD = [aR*E1R  - aL*E1L  aR*E2R  - aL*E2L;
                              aR*NE1R - aL*NE1L aR*NE2R - aL*NE2L;
                              aF*E1F  - aB*E1B  aF*E2F  - aB*E2B;
                              aF*NE1F - aB*NE1B aF*NE2F - aB*NE2B];
                        % if args.magnetic
                        %     PD = [PD;
                        %           aR*H1R  - aL*H1L  aR*H2R  - aL*H2L;
                        %           aR*NH1R - aL*NH1L aR*NH2R - aL*NH2L;
                        %           aF*H1F  - aB*H1B  aF*H2F  - aB*H2B;
                        %           aF*NH1F - aB*NH1B aF*NH2F - aB*NH2B];
                        % end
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
                % if args.magnetic
                %     [H1R,NH1R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.rho, box{l}.R.normal);
                %     [H2R,NH2R] = dGnH(wfm.k(l), wfm.mu(l), box{l}.R.pts, prx{l}.pts, prx{l}.xi,  box{l}.R.normal);
                %     [H1L,NH1L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.rho, box{l}.L.normal);
                %     [H2L,NH2L] = dGnH(wfm.k(l), wfm.mu(l), box{l}.L.pts, prx{l}.pts, prx{l}.xi,  box{l}.L.normal);
                %     [H1F,NH1F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.rho, box{l}.F.normal);
                %     [H2F,NH2F] = dGnH(wfm.k(l), wfm.mu(l), box{l}.F.pts, prx{l}.pts, prx{l}.xi,  box{l}.F.normal);
                %     [H1B,NH1B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.rho, box{l}.B.normal);
                %     [H2B,NH2B] = dGnH(wfm.k(l), wfm.mu(l), box{l}.B.pts, prx{l}.pts, prx{l}.xi,  box{l}.B.normal);
                % end

                % Update the submatrix
                obj.Qmat{l,l} = [aR*E1R  - E1L  aR*E2R  - E2L;
                                 aR*NE1R - NE1L aR*NE2R - NE2L;
                                 aF*E1F  - E1B  aF*E2F  - E2B;
                                 aF*NE1F - NE1B aF*NE2F - NE2B];
                % if args.magnetic
                %     obj.Qmat{l,l} = [obj.Qmat{l,l};
                %                      aR*H1R  - H1L  aR*H2R  - H2L;
                %                      aR*NH1R - NH1L aR*NH2R - NH2L;
                %                      aF*H1F  - H1B  aF*H2F  - H2B;
                %                      aF*NH1F - NH1B aF*NH2F - NH2B];
                % end
            end
            fprintf("filled in " + toc + "s\n");
        end

        function computeZmatrix(obj)
            % Compute the influence of near-field source points onto the
            % target points described by the radiation surfaces
            tic; fprintf("Computing Z matrix... ");
            wfm=obj.waveform; radU=obj.ceiling; radD=obj.floor; src=obj.sources;

            % Compute upper radiation surface
            obj.Zmat{1,1} = zeros(6*obj.nradpts^2, 2*obj.nsrcpts^2);
            for i=-1:1
                for j=-1:1
                    phase  = wfm.phaseAt(i,j);
                    srcpts = src{1}.D.pts + [i j 0];
                    [E1, NE1] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, srcpts, src{1}.D.tau,   radU.normal);
                    [E2, NE2] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, srcpts, src{1}.D.sigma, radU.normal);
                    obj.Zmat{1,1} = obj.Zmat{1,1} ...
                                  + phase*[  E1,  E2;
                                            NE1, NE2];
                end
            end

            % Compute lower radiation surface (if dielectric)
            if ~obj.dirichlet
                obj.Zmat{2,end} = zeros(6*obj.nradpts^2, 2*obj.nsrcpts^2);
                for i=-1:1
                    for j=-1:1
                        phase  = wfm.phaseAt(i,j);
                        srcpts = src{end}.U.pts + [i j 0];
                        [E1, NE1] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, srcpts, src{end}.U.tau,   radD.normal);
                        [E2, NE2] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, srcpts, src{end}.U.sigma, radD.normal);
                        obj.Zmat{end,end} = obj.Zmat{end,end} ...
                                          + phase*[  E1,   E2;
                                                   -NE1, -NE2];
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
            [E1, NE1] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, prx{1}.pts, prx{1}.rho, radU.normal);
            [E2, NE2] = dGnE(wfm.k(1), wfm.omega, wfm.mu(1), radU.pts, prx{1}.pts, prx{1}.xi,  radU.normal);
            obj.Vmat{1,1} = [ E1,  E2;
                             NE1, NE2];
                    
            % Compute lower radiation surface (if dielectric)
            if ~obj.dirichlet
                [E1, NE1] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, prx{end}.pts, prx{end}.rho, radD.normal);
                [E2, NE2] = dGnE(wfm.k(end), wfm.omega, wfm.mu(end), radD.pts, prx{end}.pts, prx{end}.xi,  radD.normal);
                obj.Vmat{end,end} = [  E1,   E2;
                                     -NE1, -NE2];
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
            [R,nR]        = Rayleigh(wfm.k(1), wfm.U, radU.pts, args.bragg);
            obj.Wmat{1,1} = [-blkdiag( R,  R,  R); 
                             -blkdiag(nR, nR, nR)];

            % Compute lower radiation surface (if dielectric)
            if ~obj.dirichlet
                [R,nR]        = Rayleigh(wfm.k(end), wfm.U, radD.pts, args.bragg);
                obj.Wmat{2,2} = [-blkdiag( R,  R,  R); 
                                  blkdiag(nR, nR, nR)];
            end
            fprintf("filled in " + toc + "s (" + args.bragg + " Bragg modes)\n");
        end

        function f = computeRHS(obj)
            % Form the RHS of the problem
            inc = exp(1i*obj.surfaces{1}.pts*obj.waveform.U');
            f   = [-(obj.surfaces{1}.tau  *obj.waveform.E').*inc;
                   -(obj.surfaces{1}.sigma*obj.waveform.E').*inc];
            if ~(obj.dirichlet && obj.nsurf==1)
                f = [f;
                     -(obj.surfaces{1}.tau  *obj.waveform.H').*inc;
                     -(obj.surfaces{1}.sigma*obj.waveform.H').*inc];
            end
            f = [f; zeros(height(cell2mat(obj.Amat))-height(f),1)];
        end

        function extractCoefs(obj, soln, QP)
            % tau and sigma near-field source coefficients
            c = reshape(soln, obj.nsrcpts^2, []);
            for s=1:obj.nsurf
                obj.coefs.tau{s}.D   = c(:,4*(s-1)+1);
                obj.coefs.sigma{s}.D = c(:,4*(s-1)+2);
                obj.coefs.tau{s}.U   = zeros(size(obj.coefs.tau{s}.D));
                obj.coefs.sigma{s}.U = zeros(size(obj.coefs.sigma{s}.D));
                if ~(obj.dirichlet && s==obj.nsurf)
                    obj.coefs.tau{s}.U   = c(:,4*(s-1)+3);
                    obj.coefs.sigma{s}.U = c(:,4*(s-1)+4);
                end
            end

            % rho and xi far-field proxy coefficients
            c = reshape(soln, 2*obj.nsrcpts^2, []);
            QP{1} = -QP{1}*c(:,1);
            for l=2:obj.nsurf; QP{l}=-QP{l}*[c(:,2*(l-1));c(:,2*(l-1)+1)]; end
            if ~obj.dirichlet; QP{end} = -QP{end}*c(:,2*obj.nlayer-2); end
            for l=1:obj.nlayer
                npts = obj.nprxpts^2;
                obj.coefs.rho{l} = QP{l}(1:npts);
                obj.coefs.xi{l}  = QP{l}(npts+1:2*npts);
            end

            % alpha and beta radiation coefficients
            a = QP{1}(2*obj.nprxpts^2+1:end);
            a = reshape(a,sqrt(height(a)/3),sqrt(height(a)/3),3);
            obj.coefs.alpha = squeeze(num2cell(a,[1 2]));
            obj.coefs.beta = cellfun(@(x) zeros(size(obj.coefs.alpha{1,1})), ...
                obj.coefs.alpha, 'UniformOutput', false);
            if ~obj.dirichlet
                b = QP{end}(2*obj.nprxpts^2+1:end);
                b = reshape(b,sqrt(height(b)/3),sqrt(height(b)/3),3);
                obj.coefs.beta = squeeze(num2cell(b,[1 2]));
            end
        end            

        function [reflected, transmitted] = getScatteredPower(obj)
            % Calculate the power of the reflected and transmitted
            %   scattering waves outside the cell enclosure
            % Ref: Efficient numerical solution of electromagnetic 
            %      scattering from doubly-periodic arrays of 
            %      axisymmetric objects, pp23 (App.B)
            % NOTE: This function assumes the width of the cell is 
            % of unit dimensions (i.eevalua., period = [1,1])
            wfm=obj.waveform; alpha=obj.coefs.alpha; beta=obj.coefs.beta;

            % constants
            trunc  = (height(alpha{1})-1)/2;
            period = [1 1];
            one    = ones(size(alpha{1}));
            uscale = (1/2)/(wfm.omega*wfm.mu(1));
            dscale = (1/2)/(wfm.omega*wfm.mu(end));
            
            % kappa terms
            [k_y_n, k_x_m] = meshgrid(-trunc:trunc, -trunc:trunc);
            k_x_m   = wfm.U(1) + 2*pi*k_x_m/period(1);
            k_y_n   = wfm.U(2) + 2*pi*k_y_n/period(2);
            k_zu_mn = sqrt(wfm.k(1)^2*one - k_x_m.^2 - k_y_n.^2);
            k_zd_mn = sqrt(wfm.k(end)^2*one - k_x_m.^2 - k_y_n.^2);

            % reflected wave
            x=alpha{1}; y=alpha{2}; z=alpha{3};
            power     = x.*(k_zu_mn.*conj(x) - k_x_m.*conj(z)) ...
                      - y.*(k_y_n.*conj(z)   - k_zu_mn.*conj(y));
            reflected = uscale*real(sum(sum(power)));

            % transmitted wave
            x=beta{1}; y=beta{2}; z=beta{3};
            power       = x.*(k_zd_mn.*conj(x) + k_x_m.*conj(z)) ...
                        + y.*(k_y_n.*conj(z)   + k_zd_mn.*conj(y));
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
            scat         = zeros(size(points)); 
            inc          = zeros(size(points));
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
                            tauG   = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), srcpts, src{l-1}.U.tau);
                            sigmaG = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), srcpts, src{l-1}.U.sigma);
                            Utau   = reshape(squeeze(pagemtimes(tauG,   obj.coefs.tau{l-1}.U)), [], 3);
                            Usigma = reshape(squeeze(pagemtimes(sigmaG, obj.coefs.sigma{l-1}.U)), [], 3);
                            scat(in{l},:) = scat(in{l},:) + Utau + Usigma;
                        end
                        
                        % Lower source points
                        if l ~= obj.nsurf+1
                            srcpts = src{l}.D.pts + [i j 0];
                            alpha  = wfm.phaseAt(i,j);
                            tauG   = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), srcpts, src{l}.D.tau);
                            sigmaG = alpha*GE(wfm.k(l), wfm.omega, points(in{l},:), srcpts, src{l}.D.sigma);
                            Dtau   = reshape(squeeze(pagemtimes(tauG,   obj.coefs.tau{l}.D)), [], 3);
                            Dsigma = reshape(squeeze(pagemtimes(sigmaG, obj.coefs.sigma{l}.D)), [], 3);
                            scat(in{l},:) = scat(in{l},:) + Dtau + Dsigma;
                        end
                    end
                end

                % Far-field proxy-to-target interactions
                rhoG = GE(wfm.k(l), wfm.omega, points(in{l},:), prx{l}.pts, prx{l}.rho);
                xiG  = GE(wfm.k(l), wfm.omega, points(in{l},:), prx{l}.pts, prx{l}.xi);
                rho  = reshape(squeeze(pagemtimes(rhoG, obj.coefs.rho{l})), [], 3);
                xi   = reshape(squeeze(pagemtimes(xiG,  obj.coefs.xi{l})), [], 3);
                scat(in{l},:) = scat(in{l},:) + rho + xi; 
            end

            % Apply the phase offset
            inc  = poffset.*inc;
            scat = poffset.*scat;
        end
    end
end


