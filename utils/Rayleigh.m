function [R, nR] = Rayleigh(k, U, targets, trunc)
    % Calculate the electric field of an artificial surface in an unbounded
    % cell at <targets> points that satisfies radiation conditions 
    % using Rayleigh-Bloch expansion truncated at <trunc> terms
    %
    % k: wavenumber of the incoming waveform
    % U: incoming wavevector
    % targets: Nx3 matrix of 3D points for N target points of the surface
    % period: {x,y} periodicity of the target surface
    % trunc:  truncation terms of the expansion
    %
    % NOTE: This function assumes the width of the cell is of unit
    % dimensions (i.e., period = [1,1])

    %% Variables
    mesh   = size(targets,1);
    period = [1 1];
    xterms = 2*trunc+1;
    yterms = 2*trunc+1;

    %% Initialization of radiation condition matrices
    R  = zeros(mesh, xterms*yterms);
    nR = zeros(mesh, xterms*yterms);

    %% Fill the radiation condition matrices
    for M=1:mesh
        for n=-trunc:trunc
            for m=-trunc:trunc
                 % Shorthand indexing
                 idx       = (n+trunc)*xterms+(m+trunc+1);
                 
                 % kappa terms
                 k_x_m     = U(1) + 2*pi*m/period(1);
                 k_y_n     = U(2) + 2*pi*n/period(2);
                 k_z_nm    = sqrt(k^2 - k_x_m^2 - k_y_n^2);
      
                 % Calculate R and nR
                 % Ref: Robust fast direct integral equation solver for ...
                 %      Bowei Wu, Min Hyung Cho, pp5 (29)
                 R(M,idx)  = exp(1i*dot([k_x_m k_y_n 0], targets(M,:)));
                 nR(M,idx) = 1i*k_z_nm*R(M,idx);  
            end
        end
    end
end