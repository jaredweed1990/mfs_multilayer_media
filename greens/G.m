function wave = G(k, targets, sources)
    % Calculate the free-space Green's function for a scattering wave at 
    % <targets> under the influence of point charges located at <sources>
    %
    % k: wavenumber of the incoming waveform
    % targets: Mx3 matrix of 3D points for M target points in the domain
    % sources: Nx3 matrix of 3D points for N source points in the domain

    % Variables
    M = size(targets,1);
    N = size(sources,1);

    %% Vectorize inputs for fast multiplication
    targets3d = permute(repmat(targets, 1, 1, N), [1,3,2]);
    sources3d = permute(repmat(sources, 1, 1, M), [3,1,2]);
    
    %% Calculate constants
    scalar = 1/(4*pi);
    dist   = targets3d - sources3d;
    rho    = vecnorm(dist, 2, 3);
    Eikr   = exp(1i*k*rho);

    % Return
    wave = scalar*Eikr./rho;
end