function [F, nF] = dGn(k, targets, sources, norms)
    % Calculate the normal derivative free-space Green's function for a 
    % scattering wave at <targets> with surface normals <normals> under the 
    % influence of point charges located at <sources>.
    %
    % k: wavenumber of the incoming waveform
    % targets: Mx3 matrix of 3D points for M target points in the domain
    % sources: Nx3 matrix of 3D points for N source points in the domain
    % norms:   Mx3 matrix of 3D vectors corresponding to the normals of 
    %   the target points <targets>

    % Variables
    M = size(targets,1);
    N = size(sources,1);

    %% Vectorize inputs for fast multiplication
    targets3d = permute(repmat(targets, 1, 1, N), [1,3,2]);
    sources3d = permute(repmat(sources, 1, 1, M), [3,1,2]);
    norms3d   = permute(repmat(norms, 1, 1, N), [1,3,2]);
    
    %% Calculate constants
    scalar = 1/(4*pi);
    dist   = targets3d - sources3d;
    rho    = vecnorm(dist, 2, 3);
    Eikr   = exp(1i*k*rho);

    % Calculate first-order derivative component
    f1 = Eikr.*(1i*k./rho.^2 - 1./rho.^3); 

    % Calculate the Green's matrix for surface normals
    mat = f1.*dot(norms3d, dist, 3);

    % Return
    F  = scalar*Eikr./rho;
    nF = scalar.*mat;
end